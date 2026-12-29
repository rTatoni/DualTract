# SPDX-License-Identifier: MPL-2.0
"""KUL_NIS anatomical preparation in a single-session branch workspace.

Stefan Sunaert, UZ/KUL, KUL-Radneuron/KUL_NIS. The pinned checkout and
the session and segmentation adaptations are specified in setup/compat.py.
"""
from contextlib import contextmanager
import gzip
import os
from pathlib import Path
import re
import shutil
import tempfile

import numpy as np

from .inputs import file_digest, load_image, load_structural, same_grid
from .records import KulAnatomy, PreparedExam


KUL_NIS_REVISION = "2c11248436041bffa0a63ae7f819317b03efb3ad"
MASK_COVERAGE = ("lesion", "cavity", "both")
_CONTRASTS = {"t1ce": "cT1w", "t2": "T2w", "flair": "FLAIR"}
_SUFFIXES = {"t1": "T1w", "t1_pre": "T1w", "t1ce": "ce-gadolinium_T1w",
             "t2": "T2w", "flair": "FLAIR"}


def _labels(subject, session):
    for value in (subject, session):
        if value is not None and not re.fullmatch("[a-zA-Z0-9]+", value):
            raise ValueError("Expected unprefixed alphanumeric participant and session labels")
        # KUL distinguishes contrast by matching *gadolinium* anywhere in the filename.
        if value and "gadolinium" in value:
            raise ValueError("KUL would interpret this label as a contrast marker")
    return subject or "exam", session


def _copy_image(source, dest):
    with source.open("rb") as src, dest.open("xb") as dst:
        if source.name.endswith(".nii.gz"):
            shutil.copyfileobj(src, dst)
        else:
            with gzip.GzipFile(fileobj=dst, mode="wb", mtime=0) as compressed:
                shutil.copyfileobj(src, compressed)


def stage_anatomy(work, native_t1, anatomy, *, subject=None, session=None):
    """Make private copies with the exact names searched by KUL_NIS."""
    participant, session = _labels(subject, session)
    prefix = f"sub-{participant}"
    folder = work / "BIDS" / prefix
    if session:
        folder /= "ses-" + session
        prefix += "_ses-" + session
    folder /= "anat"
    images = dict(anatomy)
    if "t1_pre" in images:
        images.pop("t1", None)
    else:
        images.setdefault("t1", native_t1)
    staged = {role: (work / "reviewed_lesion.nii.gz" if role == "lesion_mask"
                     else folder / f"{prefix}_{_SUFFIXES[role]}.nii.gz")
              for role in images}

    # NIfTI intake already stages its selected images. Never mix them with a
    # different session or additional matches for the scripts' recursive find.
    bids = work / "BIDS"
    if bids.is_symlink():
        raise FileExistsError("Unexpected KUL BIDS link")
    if bids.exists():
        files = {p for p in bids.rglob("*") if not p.is_dir()}
        if (images != staged or files != {p for p in staged.values() if p.is_relative_to(bids)}
                or any(p.is_symlink() for p in bids.rglob("*"))):
            raise FileExistsError("Unexpected or ambiguous KUL BIDS workspace")
        return staged

    folder.mkdir(parents=True, mode=0o700, exist_ok=False)
    for role, source in images.items():
        _copy_image(source, staged[role])
    return staged


@contextmanager
def _script_directory(work, names=("BIDS", "KUL_LOG", "RESULTS", "study_config")):
    """KUL scripts expand pwd unquoted, including inside shell command strings."""
    if re.fullmatch(r"[a-zA-Z0-9_./-]+", str(work)):
        yield work
        return

    # Keep data in the run tree. Only directory aliases live under a safe path.
    with tempfile.TemporaryDirectory(prefix="kul-", dir="/tmp") as tmp:
        alias = Path(tmp)
        for name in names:
            (alias / name).symlink_to(work / name, target_is_directory=True)
        try:
            yield alias
        finally:
            # The scripts make absolute links to T1w and HD-GLIO products.
            for link in work.rglob("*"):
                if link.is_symlink() and link.readlink().is_relative_to(alias):
                    dest = work / link.readlink().relative_to(alias)
                    link.unlink()
                    link.symlink_to(os.path.relpath(dest, link.parent))


def _register(branch, cwd, images, participant, session, cores):
    """Require the derivatives themselves, since the scripts can exit zero on failure."""
    target = "t1_pre" if "t1_pre" in images else "t1"
    labels = {target: "T1w", **_CONTRASTS}
    base = cwd / "BIDS" / "derivatives" / "KUL_compute" / f"sub-{participant}"
    bias = {role: base / "KUL_anat_biascorrect" / f"{label}_bc.nii.gz"
            for role, label in labels.items()}
    select_session = ("-s", session) if session else ()
    branch.command("KUL_anat_biascorrect.sh", "-p", participant, *select_session, "-v", "1",
                   cwd=cwd, outputs=bias.values())
    for role, path in bias.items():
        same_grid(load_structural(path, role), load_structural(images[role], role))

    # In the registration parser -s means a source file, not a session.
    # Participant mode with -c uses the isolated bias derivatives and is rigid.
    rigid = base / "KUL_anat_register_rigid"
    aligned = {role: rigid / f"{label}_reg2_T1w.nii.gz" for role, label in _CONTRASTS.items()}
    transforms = [rigid / "antsregister" / f"{label}_reg2_T1w0GenericAffine.mat"
                  for label in _CONTRASTS.values()]
    t1 = rigid / "T1w.nii.gz"
    branch.command("KUL_anat_register.sh", "-p", participant, "-n", cores, "-c",
                   cwd=cwd, outputs=[t1, *aligned.values(), *transforms])
    if not t1.samefile(bias[target]):
        raise ValueError("Unexpected KUL registration target")
    reference = load_structural(t1, target)
    for role, path in aligned.items():
        same_grid(load_structural(path, role), reference)
    return t1


def register_anatomy(exam, branch, *, protocol, subject=None, session=None):
    participant, session = _labels(subject, session)
    if protocol.method not in ("kul", "both") or type(protocol.cores) is not int or protocol.cores < 1:
        raise ValueError("Expected a KUL branch with a positive core budget")
    images = exam.kul_anatomy
    required = set(_CONTRASTS) | set(protocol.kul_anatomy)
    if missing := required - images.keys():
        raise ValueError("Missing KUL anatomy: " + ", ".join(sorted(missing)))
    if images.keys() - _SUFFIXES.keys():
        raise ValueError("Unexpected KUL anatomy role")
    native = load_structural(exam.native_t1, "T1")
    seen = [exam.native_t1]
    for role, source in images.items():
        image = load_structural(source, role)
        if role == "t1":
            same_grid(image, native)
            if not np.array_equal(image.dataobj, native.dataobj):
                raise ValueError("KUL target differs from the native T1")
        elif any(source.samefile(other) for other in seen):
            raise ValueError("Expected distinct anatomical series")
        seen.append(source)
    staged = stage_anatomy(branch.work, exam.native_t1, images, subject=participant, session=session)
    for name in ("KUL_LOG", "RESULTS", "study_config"):
        (branch.work / name).mkdir()
    branch.record(stage="anatomy", kul_nis_revision=KUL_NIS_REVISION)
    with _script_directory(branch.work) as cwd:
        t1 = _register(branch, cwd, staged, participant, session, protocol.cores)
        return branch.work / t1.relative_to(cwd)


def validate_mask(path, reference):
    """Require a binary volume in the declared reference grid without resampling."""
    mask = load_image(path, (3,))
    same_grid(mask, reference)
    values = np.asarray(mask.dataobj)
    if not np.isin(values, (0, 1)).all():
        raise ValueError("Expected a finite binary lesion mask")
    if not values.any() or values.all():
        raise ValueError("Empty or full-volume lesion mask")


def _reviewed(exam, branch, participant, session):
    review = exam.reviewed_mask
    mask = exam.kul_anatomy.get("lesion_mask")
    if (review is None or mask is None or review.frame != "native_t1"
            or review.coverage not in MASK_COVERAGE
            or exam.kul_anatomy.keys() - {"t1", "lesion_mask"}):
        raise ValueError("Expected a reviewed mask with known frame and coverage")
    if (mask.is_symlink() or mask.samefile(exam.native_t1) or file_digest(mask) != review.mask_sha256
            or file_digest(exam.native_t1) != review.t1_sha256):
        raise ValueError("Reviewed mask or native T1 has changed")
    native = load_structural(exam.native_t1, "T1")
    validate_mask(mask, native)
    staged = stage_anatomy(branch.work, exam.native_t1, exam.kul_anatomy,
                           subject=participant, session=session)
    target = load_structural(staged["t1"], "T1")
    same_grid(target, native)
    if not np.array_equal(target.dataobj, native.dataobj):
        raise ValueError("Reviewed mask target differs from the native T1")
    return KulAnatomy(exam.native_t1, staged["t1"], staged["lesion_mask"],
                      review.frame, review.coverage, "reviewed")


def _segment(exam, branch, protocol, participant, session):
    target = register_anatomy(exam, branch, protocol=protocol, subject=participant, session=session)
    # The historical driver selects HD-GLIO's total lesion, not ResSeg's
    # cavity or the separately reported composite. Never substitute either.
    subject = "sub-" + participant
    mask = branch.work / "RESULTS" / subject / "Lesion" / f"{subject}_hdglio_lesion_total.nii.gz"
    branch.record(stage="segmentation")
    with _script_directory(branch.work) as cwd:
        branch.command("KUL_anat_segment_tumor.sh", "-p", participant, cwd=cwd, outputs=[mask],
                       env_overrides={"DUALTRACT_KUL_WORK": str(branch.work),
                                      "DUALTRACT_KUL_CORES": str(protocol.cores)})
    if not mask.resolve().is_relative_to(branch.work):
        raise ValueError("Generated lesion mask escaped the KUL workspace")
    validate_mask(mask, load_structural(target, "registered T1"))
    frame = "t1_pre" if "t1_pre" in exam.kul_anatomy else "native_t1"
    return KulAnatomy(exam.native_t1, target, mask, frame, "lesion", "hdglio")


def prepare_anatomy(exam: PreparedExam, branch, *, protocol, subject=None, session=None) -> KulAnatomy:
    """Return a checked KUL target and mask without modifying the acquired T1."""
    participant, session = _labels(subject, session)
    if protocol.method not in ("kul", "both"):
        raise ValueError("KUL was not requested")
    if "anatomy" in branch.status:
        raise FileExistsError("KUL anatomy requires a fresh workspace")
    branch.record(state="running", stage="anatomy", anatomy="running")
    try:
        if exam.reviewed_mask is not None or "lesion_mask" in exam.kul_anatomy:
            result = _reviewed(exam, branch, participant, session)
        else:
            result = _segment(exam, branch, protocol, participant, session)
    except Exception as exc:
        branch.record(state="failed", anatomy="failed",
                      error=branch.status.get("error", type(exc).__name__))
        raise
    branch.record(anatomy="complete", mask_frame=result.frame,
                  mask_coverage=result.coverage, mask_source=result.source)
    return result
