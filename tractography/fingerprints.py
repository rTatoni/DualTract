# SPDX-License-Identifier: MPL-2.0
"""Content keys for unified stages. Paths and patient labels are never serialized to disk."""
from dataclasses import asdict, dataclass
import hashlib
import json

import nibabel as nib
import numpy as np
import pydicom

from .conversion import _reviewed_rules
from .correction import B0_MAX, HISTORICAL_STEPS
from .inputs import file_digest, nifti_inputs, sidecar
from .kul_anatomy import KUL_NIS_REVISION
from .kul_graft import KUL_VBG_REVISION
from .kul_regions import KUL_FWT_REVISION
from .kul_tracking import ALGORITHM


def digest(value):
    payload = json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False)
    return hashlib.sha256(payload.encode("utf-8")).hexdigest()


@dataclass(frozen=True)
class Key:
    digest: str
    reusable: bool = True


def fingerprint(stage, *, settings, sources, upstream, report, scope=None):
    """Hash only effective settings, role-labelled bytes and direct dependencies.

    Upstream keys identify validated output sets, including their producing
    stage's fingerprint. Unknown tool versions cannot authorize reuse.
    """
    versions = {"numpy": np.__version__, "nibabel": nib.__version__}
    if scope == "export" or (scope == "shared" and report.inventory.source == "dicom"):
        versions["pydicom"] = pydicom.__version__
    for finding in report.findings:
        item = finding.requirement
        if (scope and item.stage.split(".")[0] == scope and item.kind in ("tool", "image")):
            versions[f"{item.kind}/{item.name}"] = finding.digest or finding.version or "unresolved"
    payload = {
        "schema": 1, "stage": stage, "settings": settings, "tools": versions,
        "sources": {name: file_digest(path) for name, path in sources.items()},
        "upstream": {name: key.digest for name, key in upstream.items()},
    }
    return Key(digest(payload), "unresolved" not in versions.values()
               and all(key.reusable for key in upstream.values()))


def diffusion_key(args, report, selection=None):
    """The target anatomy and method-specific inputs are independent of diffusion."""
    protocol = args.protocol
    settings = dict(source=report.inventory.source, profile=protocol.preprocessing,
                    cores=protocol.cores, b0_max=B0_MAX, steps=HISTORICAL_STEPS)
    if protocol.preprocessing == "extended":
        settings.update(device=protocol.hd_bet_device, drift="quadratic-b<50-v1")
    if not args.preprocessed:
        settings.update(pair=protocol.paired_acquisition, pe_dir=args.pe_dir, readout=args.readout)
    sources = {}
    if args.dicom:
        rules = _reviewed_rules(protocol.conversion_config)
        settings["conversion"] = protocol.conversion_profile
        for role in ("dwi", "reverse"):
            series = selection.series[role]
            if not series.files:
                raise ValueError(f"No selected {role} instances")
            if role not in rules:
                raise ValueError(f"Missing reviewed rule for selected {role}")
            settings[role] = {"series": series.uid, "rule": rules[role],
                              "instances": sorted(file_digest(p) for p in series.files)}
    else:
        inputs = nifti_inputs(args)
        sources.update(dwi=inputs.dwi, bval=inputs.bval, bvec=inputs.bvec)
        if args.preprocessed:
            sources["record"] = args.processing_record
        else:
            if inputs.reverse is None:
                raise ValueError("Historical correction requires a primary DWI and a reverse reference")
            sources["reverse"] = inputs.reverse
            for role, image in (("dwi", inputs.dwi), ("reverse", inputs.reverse)):
                for suffix in ((".json",) if role == "dwi" else (".json", ".bval", ".bvec")):
                    path = sidecar(image, suffix)
                    if path.exists():
                        sources[role + suffix] = path
    return fingerprint("diffusion", scope="shared", settings=settings, sources=sources,
                       upstream={}, report=report)


def native_key(method, args, report, exam, diffusion):
    protocol = args.protocol
    settings = dict(cores=protocol.cores, bundles=list(args.bundles))
    sources = {}
    if method == "tractseg":
        settings.update(fibers=protocol.tractseg_fibers, image=protocol.tractseg_image)
    elif method == "kul":
        targets = protocol.kul_targets(args.bundles)
        sources.update(exam.kul_anatomy)
        sources["native_t1"] = exam.native_t1
        settings.update(mask=asdict(exam.reviewed_mask) if exam.reviewed_mask else "hdglio",
                        tissue=protocol.kul_tissue_model, bias=exam.needs_kul_bias,
                        graft_mask=protocol.kul_graft_mask,
                        pairs=dict(zip(args.bundles, targets, strict=True)),
                        counts=targets, mode=protocol.kul_tracking_mode,
                        algorithm=ALGORITHM, revisions=[KUL_NIS_REVISION, KUL_VBG_REVISION,
                                                        KUL_FWT_REVISION])
    else:
        raise ValueError("Expected one reconstruction method")
    return fingerprint(method + ".native", scope=method, settings=settings, sources=sources,
                       upstream={"diffusion": diffusion}, report=report)


def registration_key(exam, report):
    return fingerprint("registration", scope="registration", report=report, upstream={},
                       settings={"type": "rigid", "cores": report.inventory.cores},
                       sources={"fixed": exam.native_t1, "moving": exam.mean_b0})


def alignment_key(result, exam, report, native, registration=None):
    inputs = {"native": native}
    sources = {"reference": result.reference, "target": exam.native_t1}
    if result.source_space == "native_dwi":
        if registration is None:
            raise ValueError("Missing validated registration")
        inputs["registration"] = registration
    elif result.to_native_t1:
        sources["mapping"] = result.to_native_t1.path
    return fingerprint(result.method + ".aligned", report=report, upstream=inputs,
                       settings={"space": result.source_space, "coordinates": "RAS+ mm"},
                       sources=sources)


def export_key(method, template, report, aligned):
    return fingerprint(method + ".export", scope="export", report=report,
                       settings={"reference_pixels": "uint16"},
                       sources={"template": template}, upstream={"aligned": aligned})
