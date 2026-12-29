# SPDX-License-Identifier: MPL-2.0
"""Opt-in shared processing after paired correction, before reconstruction."""
from dataclasses import replace
import json
import shutil

import nibabel as nib
import numpy as np

from .correction import B0_MAX
from .drift import brain_mask, correct_drift
from .inputs import gradients, load_image, load_structural, mean_reference, same_grid
from .protocol import Protocol
from .records import PreparedExam


def _extract(shared, work, exam, image, device):
    shared.record(stage="brain extraction", brain_extraction="running", hd_bet_device=device)
    reference = exam.mean_b0
    mean = load_structural(reference, "mean b0")
    same_grid(mean, image)
    if not reference.name.endswith(".nii.gz"):
        reference = work / "input_b0.nii.gz"
        nib.save(mean, reference)
    # HD-BET 2 saves the mask only on request, with the _bet suffix.
    brain, mask = work / "brain.nii.gz", work / "brain_bet.nii.gz"
    shared.command("hd-bet", "-i", reference, "-o", brain, "-device", device,
                   "--save_bet_mask", cwd=work, outputs=[brain, mask])
    same_grid(load_structural(brain, "extracted brain"), image)
    region = brain_mask(mask, image)
    shared.record(brain_extraction="applied", brain_voxels=int(region.sum()))
    return mask, region


def _bias(shared, work, exam, image, mask, region, threads):
    shared.record(stage="bias correction", bias="running")
    corrected = work / "bias_corrected.nii.gz"
    field = work / "bias_field.nii.gz"
    shared.command("dwibiascorrect", "ants", exam.corrected_nifti, corrected,
                   "-fslgrad", exam.bvec, exam.bval, "-mask", mask, "-bias", field,
                   *threads, outputs=[corrected, field])
    bias = load_image(field, (3,))
    same_grid(bias, image)
    values = np.asarray(bias.dataobj)
    if not np.isfinite(values).all() or (values[region] <= 0).any():
        raise ValueError("Invalid bias field inside the brain mask")
    result = load_image(corrected, (4,))
    same_grid(result, image)
    if result.shape != image.shape:
        raise ValueError("Bias correction changed the DWI volume count")
    shared.record(bias="applied")
    return corrected


def extend(exam: PreparedExam, shared, protocol: Protocol) -> PreparedExam:
    """Derive both branch inputs from the same final signal and corrected gradients."""
    if protocol.preprocessing != "extended":
        raise ValueError("Extended preparation requires the extended profile")
    work = shared.work / "extended"
    work.mkdir(mode=0o700)
    diagnostics = work / "drift.json"
    shared.record(stage="extended", drift_diagnostics=str(diagnostics.relative_to(shared.out)))
    if "signal_drift" in exam.corrections:
        if exam.needs_kul_bias:
            raise ValueError("Prior drift correction requires documented bias correction")
        report = {"outcome": "skipped", "reason": "Already corrected in the verified input"}
        diagnostics.write_text(json.dumps(report, indent=2) + "\n")
        shared.record(brain_extraction="not needed", bias="prior", drift=report)
        return exam

    image = load_image(exam.corrected_nifti, (4,))
    indices = gradients(image, exam.bval, exam.bvec, b0_max=B0_MAX)
    steps = exam.corrections
    threads = ("-nthreads", protocol.cores)
    try:
        mask, region = _extract(shared, work, exam, image, protocol.hd_bet_device)
        if exam.needs_kul_bias:
            source = _bias(shared, work, exam, image, mask, region, threads)
            steps += ("dwibiascorrect",)
        else:
            source = exam.corrected_nifti
            shared.record(bias="prior")
    except Exception as exc:
        stage = "bias" if shared.status.get("bias") == "running" else "brain_extraction"
        reason = "Bias correction failed" if stage == "bias" else "Brain extraction failed"
        report = {"outcome": "skipped", "reason": reason}
        diagnostics.write_text(json.dumps(report, indent=2) + "\n")
        shared.record(state="failed", **{stage: "failed"}, drift=report, error=type(exc).__name__)
        raise

    shared.record(stage="signal drift")
    final = work / "corrected.nii.gz"
    try:
        report = correct_drift(source, mask, exam.bval, final, diagnostics)
    except Exception as exc:
        shared.record(state="failed", drift={"outcome": "failed", "reason": str(exc)})
        raise
    shared.record(drift={k: report[k] for k in ("outcome", "reason") if k in report})
    if report["outcome"] == "applied":
        steps += ("signal_drift",)

    shared.record(stage="extended outputs")
    result = load_image(final, (4,))
    same_grid(result, image)
    bval, bvec = work / "corrected.bval", work / "corrected.bvec"
    shutil.copyfile(exam.bval, bval)
    shutil.copyfile(exam.bvec, bvec)
    if not np.array_equal(gradients(result, bval, bvec, b0_max=B0_MAX), indices):
        raise ValueError("Extended processing changed the reference volumes")
    mean = work / "mean_b0.nii.gz"
    mean_reference(result, indices, mean)
    mif = work / "corrected.mif"
    shared.command("mrconvert", final, mif, "-fslgrad", bvec, bval, *threads, outputs=[mif])
    return replace(exam, corrected_nifti=final, corrected_mif=mif, bvec=bvec, bval=bval,
                   mean_b0=mean, corrections=steps)
