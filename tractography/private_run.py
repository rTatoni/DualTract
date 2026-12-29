# SPDX-License-Identifier: MPL-2.0
"""Ownership, case binding and writer exclusion for private unified runs."""
from contextlib import contextmanager
import fcntl
import json
import os
import stat


def check_sources(args, selection):
    """Include nested private records and implicit sidecars in isolation checks."""
    from .inputs import nifti_inputs, sidecar
    from .nifti import _record

    if selection:
        paths = [p for series in selection.series.values() for p in series.files]
        paths.append(args.protocol.conversion_config)
    else:
        inputs = nifti_inputs(args)
        paths = [inputs.bval, inputs.bvec]
        for image in (inputs.dwi, inputs.t1, inputs.reverse):
            if image:
                paths.append(sidecar(image, ".json"))
        if inputs.reverse:
            paths.extend(sidecar(inputs.reverse, suffix) for suffix in (".bval", ".bvec"))
        for record, option, keys in (
            (args.processing_record, "--processing-record", ("mif", "mean_b0", "source_sz")),
            (args.kul_anatomy, "--kul-anatomy", ("t1ce", "t1_pre", "t2", "flair", "lesion_mask")),
        ):
            if record:
                data = _record(record, option)
                paths.extend(record.parent / data[k] for k in keys if isinstance(data.get(k), str))
    if any(path and path.resolve().is_relative_to(args.out) for path in paths):
        raise ValueError("Keep all resume inputs outside --out")


def case_identity(args, selection):
    from .fingerprints import digest

    # A corrected acquisition can change in place. Its content is a stage
    # dependency, while intake location and case labels identify the run.
    source = "dicom" if args.dicom else "raw" if args.raw else "preprocessed"
    identity = [source, str(args.dicom or args.raw or args.preprocessed),
                str(args.t1), args.subject or "exam", args.session,
                selection.study_uid if selection else None]
    return {"schema": 2, "identity": digest(identity)}


def private_directory(path):
    info = path.lstat()
    if (not stat.S_ISDIR(info.st_mode) or info.st_uid != os.getuid()
            or info.st_mode & 0o077):
        raise ValueError(f"Expected owner-only directory for {path.name}")


def check_file(path, *, private=False):
    if path.is_symlink():
        raise ValueError(f"Linked run file {path.name}")
    if path.exists():
        info = path.stat()
        if (not stat.S_ISREG(info.st_mode) or info.st_uid != os.getuid()
                or info.st_nlink != 1 or (private and info.st_mode & 0o077)):
            raise ValueError(f"Invalid run file {path.name}")


def check_layout(root, case):
    marker = root / "case.json"
    check_file(marker, private=True)
    try:
        identity = json.loads(marker.read_text())
    except (OSError, ValueError):
        identity = None
    if not case.get("identity") or case != identity:
        raise ValueError("Missing or incompatible unified case identity")
    check_file(root / "status.json", private=True)
    for name in ("shared", "registration", "kul", "tractseg", "history"):
        folder = root / name
        if not folder.exists() and not folder.is_symlink():
            continue
        private_directory(folder)
        if name == "history":
            continue
        work = folder / "work"
        if work.is_symlink() or (work.exists() and not work.is_dir()):
            raise ValueError(f"Invalid workspace for {name}")
        check_file(folder / "status.json", private=True)
        check_file(folder / "commands.log")


@contextmanager
def exclusive_directory(root, resume):
    if not resume:
        root.mkdir(mode=0o700, parents=True, exist_ok=False)
    private_directory(root)
    descriptor = os.open(root, os.O_DIRECTORY | os.O_NOFOLLOW)
    try:
        try:
            fcntl.flock(descriptor, fcntl.LOCK_NB | fcntl.LOCK_EX)
        except BlockingIOError as exc:
            raise RuntimeError("Another process holds the unified run lock") from exc
        yield
    finally:
        os.close(descriptor)
