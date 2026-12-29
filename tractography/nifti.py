# SPDX-License-Identifier: MPL-2.0
"""Unified intake for supplied NIfTI files. Source images are read-only.

Private JSON paths are relative to the record. --kul-anatomy maps t1ce, t2,
flair and any configured t1_pre to files. Alternatively supply lesion_mask,
reviewed=true, frame=native_t1, t1_sha256 and lesion_sha256.
The optional coverage field accepts lesion (default), cavity or both.

--processing-record uses version=1, frame="native_dwi", a 4x4 affine,
volume_count, gradients="corrected_fsl", corrections=["dwidenoise",
"mrdegibbs", "dwifslpreproc -rpe_pair"] and a boolean bias_corrected.
Optional drift_corrected=true declares subsequent signal drift correction
and requires bias_corrected=true. Omission means no prior drift correction.
The sha256 object maps dwi, bval, bvec and any optional mif or mean_b0
to lowercase hex digests of the final files. Optional representations
have corresponding top-level path fields. The record attests that the
MIF embeds the same corrected gradients.

Version 2 is reserved for native DSI Studio exports from an eddy- and
b0-bias-corrected source_sz. Bind the original .sz and all three exported
files by digest. Never reuse a supplied MIF or reference for this format.
"""
from dataclasses import replace
import json

import numpy as np

from .correction import B0_MAX, HISTORICAL_STEPS, correct_raw, corrected_exam
from .inputs import (
    file_digest, gradients, load_image, load_structural, mean_reference, nifti_inputs, same_grid,
)
from .kul_anatomy import MASK_COVERAGE, stage_anatomy, validate_mask
from .protocol import PREPROCESSING
from .records import DSI_STEPS, ConvertedExam, PreparedExam, ReviewedMask


def _record(path, option):
    def unique(pairs):
        data = dict(pairs)
        if len(data) != len(pairs):
            raise ValueError(f"Duplicate key in {option}")
        return data

    if path is None or not path.is_file():
        raise ValueError(f"Expected a private JSON file for {option}")
    data = json.loads(path.read_text(encoding="utf-8"), object_pairs_hook=unique)
    if not isinstance(data, dict):
        raise ValueError(f"Expected a JSON object for {option}")
    return data


def _file(parent, value):
    if not isinstance(value, str) or not value.strip():
        raise ValueError("Expected a non-empty file path in the private record")
    path = (parent / value).resolve()
    if not path.is_file() or not path.stat().st_size:
        raise ValueError("Missing or empty file in the private record")
    return path


def lesion_source(path):
    """Choose preflight dependencies only. Intake still validates the full record."""
    data = _record(path, "--kul-anatomy")
    return "reviewed" if "lesion_mask" in data else "hdglio"


def _anatomy(args, inputs):
    native = load_structural(inputs.t1, "T1")
    if inputs.reverse and inputs.reverse.samefile(inputs.t1):
        raise ValueError("Use distinct images for native T1 and reverse reference")
    if args.method == "tractseg":
        return {}, None
    record = _record(args.kul_anatomy, "--kul-anatomy")
    parent = args.kul_anatomy.parent
    if "lesion_mask" in record:
        required = {"lesion_mask", "reviewed", "frame", "t1_sha256", "lesion_sha256"}
        coverage = record.pop("coverage", "lesion")
        if coverage not in MASK_COVERAGE:
            raise ValueError("Unknown reviewed mask coverage")
        if (set(record) != required or record["reviewed"] is not True
                or record["frame"] != "native_t1"):
            raise ValueError("Expected a reviewed lesion mask in the native T1 frame")
        path = _file(parent, record["lesion_mask"])
        if (path.samefile(inputs.t1) or record["t1_sha256"] != file_digest(inputs.t1)
                or record["lesion_sha256"] != file_digest(path)):
            raise ValueError("Reviewed lesion record does not match the T1 and mask")
        validate_mask(path, native)
        review = ReviewedMask(record["frame"], coverage, record["t1_sha256"], record["lesion_sha256"])
        return {"lesion_mask": path}, review

    # The historical HD-GLIO script checks all three contrasts plus non-contrast T1.
    required = {"t1ce", "t2", "flair"} | set(args.protocol.kul_anatomy)
    if set(record) != required:
        raise ValueError("Expected KUL anatomy roles: " + ", ".join(sorted(required)))
    anatomy = {}
    for role, value in record.items():
        path = _file(parent, value)
        if any(other and path.samefile(other) for other in
               (inputs.t1, inputs.dwi, inputs.reverse, *anatomy.values())):
            raise ValueError("Use distinct images for KUL anatomy")
        load_structural(path, role)
        anatomy[role] = path
    return anatomy, None


def _treatments(data):
    bias, drift = data.get("bias_corrected"), data.get("drift_corrected", False)
    if type(bias) is not bool or type(drift) is not bool or (drift and not bias):
        raise ValueError("Unclear prior bias treatment or drift correction")
    return (("dwibiascorrect",) if bias else ()) + (("signal_drift",) if drift else ())


def prior_treatments(path):
    """Plan dependencies only. Intake still checks the record and all file digests."""
    data = _record(path, "--processing-record")
    if data.get("version") == 2 and data.get("corrections") == list(DSI_STEPS):
        return DSI_STEPS
    return _treatments(data)


def _verified_record(path, inputs, image, sources):
    data = _record(path, "--processing-record")
    keys = {"version", "frame", "affine", "volume_count", "gradients",
            "corrections", "bias_corrected", "sha256"}
    version = data.get("version")
    if type(version) is not int or version not in (1, 2):
        raise ValueError("Unsupported processing record version")
    optional = {"mif", "mean_b0"} & data.keys()
    extra_hashes = {}
    if version == 2:
        if (set(data) != keys | {"source_sz"} or data["bias_corrected"] is not True
                or data["corrections"] != list(DSI_STEPS)):
            raise ValueError("Expected a complete DSI Studio correction record")
        source = _file(path.parent, data["source_sz"])
        if source.suffix != ".sz":
            raise ValueError("Expected the original DSI Studio .sz file")
        extra_hashes["source_sz"] = file_digest(source)
        steps = DSI_STEPS
    elif set(data) - {"drift_corrected"} != keys | optional:
        raise ValueError("Expected a complete version 1 processing record")
    elif data["corrections"] != list(HISTORICAL_STEPS):
        raise ValueError("Unclear prior correction")
    else:
        steps = HISTORICAL_STEPS + _treatments(data)
    if data["gradients"] != ("dsi_lps_to_fsl" if version == 2 else "corrected_fsl"):
        raise ValueError("Expected corrected FSL gradient provenance")
    if type(data["volume_count"]) is not int or data["volume_count"] != image.shape[3]:
        raise ValueError("Processing record volume count mismatch")
    affine = np.asarray(data["affine"])
    if (data["frame"] != "native_dwi" or affine.shape != (4, 4)
            or affine.dtype.kind not in "iuf"
            or not np.allclose(image.affine, affine, atol=1e-3, rtol=0)):
        raise ValueError("Processing record frame or affine mismatch")

    files = {key: _file(path.parent, data[key]) for key in optional}
    expected = {"dwi": sources["dwi"].removeprefix("sha256:"),
                "bval": file_digest(inputs.bval), "bvec": file_digest(inputs.bvec)}
    expected.update(extra_hashes)
    expected.update({key: file_digest(file) for key, file in files.items()})
    if data["sha256"] != expected:
        raise ValueError("Processing record does not match the image, gradients or derivatives")
    if "mif" in files and files["mif"].suffix != ".mif":
        raise ValueError("Expected a corrected MIF with embedded gradients")
    if "mean_b0" in files:
        same_grid(load_structural(files["mean_b0"], "mean b0"), image)
    return files, steps


def _preprocessed(args, shared, inputs, sources, reconnect):
    image = load_image(inputs.dwi, (4,))
    indices = gradients(image, inputs.bval, inputs.bvec, b0_max=B0_MAX)
    files, steps = _verified_record(args.processing_record, inputs, image, sources)
    work = shared.work / "preprocessed"
    if reconnect:
        files.setdefault("mean_b0", work / "mean_b0.nii.gz")
        files.setdefault("mif", work / "corrected.mif")
    else:
        work.mkdir(mode=0o700, exist_ok=False)
    if "mean_b0" not in files:
        files["mean_b0"] = work / "mean_b0.nii.gz"
        mean_reference(image, indices, files["mean_b0"])
    if "mif" not in files:
        files["mif"] = work / "corrected.mif"
        shared.command("mrconvert", inputs.dwi, files["mif"], "-fslgrad", inputs.bvec,
                       inputs.bval, "-nthreads", args.cores, outputs=[files["mif"]])
    return PreparedExam(
        corrected_mif=files["mif"], corrected_nifti=inputs.dwi, bval=inputs.bval,
        bvec=inputs.bvec, mean_b0=files["mean_b0"], native_t1=inputs.t1,
        source_ids=sources, corrections=steps,
    )


def prepare_nifti(args, run, *, reconnect=False, stage_anatomy_now=True) -> PreparedExam:
    """Adapt supplied acquisitions for a UnifiedRun, without any DICOM intake."""
    if args.dicom or args.protocol is None or args.preprocessing not in PREPROCESSING:
        raise ValueError("Expected unified NIfTI input")
    inputs = nifti_inputs(args)
    if not inputs.bval.is_file() or not inputs.bvec.is_file():
        raise ValueError("NIfTI input requires both bval and bvec files")
    if args.raw and (not inputs.reverse or not inputs.reverse.is_file()):
        raise ValueError("Historical correction requires a primary DWI and a reverse reference")
    anatomy, review = _anatomy(args, inputs)
    images = {"dwi": inputs.dwi, "t1": inputs.t1, **anatomy}
    if args.raw:
        images["reverse"] = inputs.reverse
    sources = {role: "sha256:" + file_digest(path) for role, path in images.items()}
    if args.raw:
        exam = ConvertedExam(images, sources, inputs.bval, inputs.bvec)
        if reconnect:
            result = corrected_exam(exam, run.shared.work / "correction")
        else:
            result = correct_raw(exam, run.shared, cores=args.cores,
                                 pe_dir=args.pe_dir, readout=args.readout)
    else:
        result = _preprocessed(args, run.shared, inputs, sources, reconnect)
    # The unified adapter stages its own copies only on a native KUL miss.
    if not anatomy or reconnect or not stage_anatomy_now:
        return replace(result, kul_anatomy=anatomy, reviewed_mask=review)
    staged = stage_anatomy(run.branches["kul"].work, args.t1, anatomy,
                           subject=args.subject, session=args.session)
    if review:
        if file_digest(anatomy["lesion_mask"]) != review.mask_sha256:
            raise ValueError("Reviewed lesion mask changed during preparation")
        # Staging may gzip a supplied .nii. Bind subsequent checks to that private copy.
        review = replace(review, mask_sha256=file_digest(staged["lesion_mask"]))
    return replace(result, kul_anatomy=staged, reviewed_mask=review)
