# SPDX-License-Identifier: MPL-2.0
"""Resolve verified branch frames and move scanner-space points to native T1."""
from dataclasses import replace
import shutil

import nibabel as nib
import numpy as np

from .inputs import check_tracks, file_digest, load_image
from .protocol import validate_bundles
from .records import BranchResult
from .registration import HistoricalRegistration


def resolve_mapping(result: BranchResult, registration: HistoricalRegistration):
    """Return a forward world matrix and its path, or two Nones for pass-through."""
    exam = registration.exam
    space, reference = result.source_space, result.reference
    mapping = result.to_native_t1
    if not space or space in ("unknown", "unresolved") or reference is None:
        raise ValueError("Coordinate frame unresolved")
    if space == "native_t1":
        if reference != exam.native_t1 or mapping is not None:
            raise ValueError("Conflicting native T1 reference or redundant transform")
        return None, None
    if space == "native_dwi":
        if reference != exam.mean_b0 or mapping is not None:
            raise ValueError("Conflicting native DWI reference or transform")
        path = registration.path
    else:
        if (mapping is None or mapping.source_space != space or mapping.reference != reference
                or mapping.native_t1 != exam.native_t1 or not mapping.evidence.strip()
                or mapping.path.resolve() == registration.path.resolve()):
            raise ValueError("Missing verified mapping from branch reference to native T1")
        path = mapping.path

    if any(path.resolve() == previous.resolve() for previous in result.transform_history):
        raise ValueError("Transform already applied to this result")
    if mapping is None:
        return registration.forward, path
    if file_digest(path) != mapping.sha256:
        raise ValueError("Verified point mapping has changed")
    matrix = np.loadtxt(path)
    if (matrix.shape != (4, 4) or not np.isfinite(matrix).all()
            or not np.array_equal(matrix[3], [0, 0, 0, 1])
            or np.linalg.det(matrix[:3, :3]) <= 0 or np.linalg.matrix_rank(matrix[:3, :3]) < 3):
        raise ValueError("Invalid forward RAS+ mm affine")
    return matrix, path


def mapped_tracks(path, source, target, forward):
    """Validate points in each reference and apply at most one world transform."""
    tract = nib.streamlines.load(str(path)).tractogram
    check_tracks(tract.streamlines, source)
    if forward is not None:
        tract.apply_affine(forward)
        check_tracks(tract.streamlines, target)
    return tract.streamlines


def _write_checked(path, dest, source, target, forward):
    lines = mapped_tracks(path, source, target, forward)
    if forward is None:
        shutil.copyfile(path, dest)
    else:
        # TCK coordinates are already scanner RAS+ mm.
        output = nib.streamlines.Tractogram(lines, affine_to_rasmm=np.eye(4))
        nib.streamlines.save(output, str(dest))
    saved = nib.streamlines.TckFile.load(str(dest))
    check_tracks(saved.streamlines, target)
    if (len(saved.streamlines) != len(lines)
            or int(saved.header.get("count", len(lines))) != len(lines)):
        raise ValueError(f"Streamline count changed on write for {path.name}")
    if any(not np.array_equal(actual, expected if forward is None else
                              expected.astype(np.float32, copy=False))
           for actual, expected in zip(saved.streamlines, lines)):
        raise ValueError(f"Streamline points changed on write for {path.name}")
    return len(lines)


def _provenance(path, root):
    """Keep external paths private while identifying the exact reviewed file."""
    record = {"sha256": file_digest(path)}
    if path.is_relative_to(root):
        record["path"] = str(path.relative_to(root))
    return record


def align_branch(result: BranchResult, branch, registration: HistoricalRegistration) -> BranchResult:
    """Publish a complete method's T1 set only after every TCK passes read-back."""
    validate_bundles(result.bundles)
    if result.method != branch.out.name:
        raise ValueError("Mismatched alignment branch")
    for name, path in result.bundles.items():
        if path != branch.out / "native" / f"{name}.tck" or path.resolve() != path:
            raise ValueError(f"Unexpected native bundle for {name}")

    forward, transform = resolve_mapping(result, registration)
    t1 = registration.exam.native_t1
    target = load_image(t1, (3,))
    source = target if forward is None else load_image(result.reference, (3,))
    pending = branch.work / "aligned_pending"
    aligned = branch.out / "aligned"
    pending.mkdir()
    counts = {}
    native_counts = branch.status.get("streamlines", {})
    for name, path in result.bundles.items():
        dest = pending / f"{name}_T1.tck"
        counts[name] = _write_checked(path, dest, source, target, forward)
        if name in native_counts and counts[name] != native_counts[name]:
            raise ValueError(f"Native streamline count changed for {name}")

    output, summary = aligned_result(result, branch, t1, transform, counts)
    pending.rename(aligned)
    branch.record(state="complete", alignment="complete", aligned=summary)
    return output


def aligned_result(result, branch, t1, transform, counts):
    """Derive the expected T1 paths and provenance from the validated inputs."""
    paths = {name: branch.out / "aligned" / f"{name}_T1.tck" for name in result.bundles}
    history = result.transform_history + ((transform,) if transform is not None else ())
    evidence = result.frame_evidence
    if result.to_native_t1 is not None:
        evidence += (result.to_native_t1.evidence,)
    elif transform is not None:
        evidence += ("ANTs rigid mean b0 to native T1 in RAS+ mm",)

    root = branch.out.parent
    summary = {
        "space": "native_t1", "reference": _provenance(t1, root),
        "source_space": result.source_space, "source_reference": _provenance(result.reference, root),
        "transform_history": [_provenance(path, root) for path in history],
        "operation": "pass-through" if transform is None else "forward RAS+ mm",
        "frame_evidence": list(evidence), "streamlines": counts,
        "bundles": {name: str(p.relative_to(root)) for name, p in paths.items()},
        "quality_control": "visual review required",
    }
    return replace(result, bundles=paths, source_space="native_t1", reference=t1,
                   transform_history=history, frame_evidence=evidence, to_native_t1=None), summary
