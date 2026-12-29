# SPDX-License-Identifier: MPL-2.0
"""Reconstruct expected products from current inputs and verified dependencies."""
from dataclasses import replace

from . import completion, fingerprints
from .alignment import aligned_result, resolve_mapping
from .completion import Completion
from .correction import corrected_exam
from .nifti import prepare_nifti
from .records import BranchResult


def diffusion(args, run, converted, key):
    shared = run.shared
    saved = Completion.details(shared.out, "diffusion", key)
    if not saved:
        return None
    if args.dicom:
        exam = corrected_exam(converted, shared.work / "correction")
    else:
        exam = prepare_nifti(args, run, reconnect=True)
    details = saved.get("details")
    if not isinstance(details, dict) or details.keys() - set(completion.DIFFUSION_FIELDS):
        return None
    drift = details.get("drift")
    if args.preprocessing == "extended":
        if not isinstance(drift, dict) or drift.get("outcome") not in ("applied", "skipped"):
            return None
    if args.preprocessing == "extended" and "signal_drift" not in exam.corrections:
        work = shared.work / "extended"
        steps = exam.corrections
        if exam.needs_kul_bias:
            steps += ("dwibiascorrect",)
        if drift["outcome"] == "applied":
            steps += ("signal_drift",)
        exam = replace(exam, corrected_mif=work / "corrected.mif",
                       corrected_nifti=work / "corrected.nii.gz",
                       bval=work / "corrected.bval", bvec=work / "corrected.bvec",
                       mean_b0=work / "mean_b0.nii.gz", corrections=steps)
    output = completion.diffusion_record(shared, exam, key, details=details).verified()
    if output:
        shared.record(**details, reused=True)
        return exam, output
    return None


def native(branch, exam, names, key):
    saved = Completion.details(branch.out, "native", key)
    if not saved:
        return None
    space = saved.get("space")
    counts, evidence = saved.get("counts"), saved.get("evidence")
    if (space not in ("native_dwi", "native_t1")
            or not isinstance(counts, dict) or set(counts) != set(names)
            or any(type(n) is not int or n < 1 for n in counts.values())
            or not isinstance(evidence, list) or not all(isinstance(s, str) for s in evidence)):
        return None
    paths = {name: branch.out / "native" / f"{name}.tck" for name in names}
    reference = exam.mean_b0 if space == "native_dwi" else exam.native_t1
    result = BranchResult(branch.out.name, paths, space, reference, frame_evidence=evidence)
    output = completion.tracks_record(branch, result, key, counts=counts).verified()
    if output:
        branch.record(streamlines=counts, native_reused=True)
        return result, output
    return None


def retire_export(branch):
    branch.retire("export.complete.json", "dicom", "work/dicom_pending", "work/export")


def retire_alignment(branch):
    retire_export(branch)
    branch.retire("aligned.complete.json", "aligned", "work/aligned_pending")


def registration(run, registration, report):
    stage = run.registration
    key = fingerprints.registration_key(registration.exam, report)
    if run.resuming:
        output = completion.registration_record(registration, key).verified()
        if output:
            stage.record(state="complete", reused=True, forward=registration.path.name,
                         point_map="native_dwi -> native_t1 (RAS+ mm)",
                         overlay="work/rigid_Warped.nii.gz", quality_control="visual review required")
            return replace(registration, verified=True), output
        stage.restart()
        for branch in (*run.branches.values(), *run.inactive.values()):
            if branch.status.get("space") == "native_dwi":
                retire_alignment(branch)
    try:
        _ = registration.forward
        # Discover optional ANTs products only after the new run writes them.
        return registration, completion.registration_record(registration, key).commit()
    except Exception as exc:
        stage.record(state="failed", error=stage.status.get("error", type(exc).__name__))
        raise


def aligned(branch, result, registration, key):
    if not (branch.out / "aligned.complete.json").is_file():
        return None
    _, transform = resolve_mapping(result, registration)
    counts = branch.status["streamlines"]
    candidate, summary = aligned_result(result, branch, registration.exam.native_t1, transform, counts)
    verified = completion.tracks_record(branch, candidate, key, aligned=True, counts=counts).verified()
    if verified:
        branch.record(state="complete", alignment="complete", aligned=summary, alignment_reused=True)
        return candidate, verified
    return None
