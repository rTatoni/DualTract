# SPDX-License-Identifier: MPL-2.0
"""Bundle-specific tracking with KUL-Radneuron's adapted KUL_FWT driver."""
from contextlib import contextmanager
from itertools import pairwise
from pathlib import Path
import shutil
import tempfile

import nibabel as nib
from nibabel.streamlines.tractogram_file import DataError, HeaderError
import numpy as np

from .inputs import check_tracks, file_digest, load_image, same_grid
from .kul_anatomy import _script_directory, prepare_anatomy
from .kul_graft import prepare_graft
from .kul_model import prepare_model
from .kul_parcellation import prepare_parcellation
from .kul_regions import (
    KUL_FWT_REVISION, _products, _require, config_bytes, fwt_arguments, inclusion_roles,
    prepare_regions,
)
from .protocol import Protocol
from .records import BranchResult, PreparedExam


TCK_DRIVER = "KUL_FWT_make_TCKs.sh"
# Digest after the pinned Scilpy adaptations in setup/compat.py.
TCK_SHA256 = "620f5155fa62a37535e22208a33a59abb94aee18eb3f59e2fdf96242856731f6"
ALGORITHM = "iFOD2"
FBC = "kul-fbc"


@contextmanager
def _driver_directory():
    driver = shutil.which(TCK_DRIVER)
    if not driver or file_digest(Path(driver)) != TCK_SHA256:
        raise ValueError(f"Expected adapted {TCK_DRIVER} from KUL_FWT {KUL_FWT_REVISION}")
    # The driver uses 'which' on itself, then 'find -type f' on the template
    # directory. Neither a linked directory nor linked templates match.
    with tempfile.TemporaryDirectory(prefix="kul-tck-", dir="/tmp") as tmp:
        root = Path(tmp)
        (root / TCK_DRIVER).symlink_to(Path(driver).resolve())
        templates = root / "KUL_FWT_templates"
        templates.mkdir()
        for name in ("T1_preunbiased.nii.gz", "T1_UKBB_brain_mask.nii.gz"):
            source = (Path(driver).parent / templates.name / name).resolve()
            _require(source)
            shutil.copyfile(source, templates / name)
        yield root


def _validate_request(protocol):
    if protocol.method not in ("kul", "both") or type(protocol.cores) is not int or protocol.cores < 1:
        raise ValueError("Expected a KUL branch with a positive core budget")
    # The historical driver uses bundle-specific mode 1. The thesis describes
    # whole-brain segmentation (mode 2), which has a different output contract.
    if type(protocol.kul_tracking_mode) is not int or protocol.kul_tracking_mode != 1:
        raise ValueError("Only bundle-specific KUL tracking (-T 1) is supported")


def _check_handoff(regions, branch, targets):
    if (branch.status.get("regions") != "complete"
            or branch.status.get("kul_fwt_revision") != KUL_FWT_REVISION
            or branch.status.get("kul_targets") != targets or regions.targets != tuple(targets)):
        raise ValueError("Tracking requires completed FWT regions for the requested bundles")
    root = branch.work / "regions"
    if regions.output.parent != root or regions.config != root / "config/bundles.csv":
        raise ValueError("Unexpected FWT workspace")
    _require(regions.config)
    if regions.config.read_bytes() != config_bytes(targets):
        raise ValueError("FWT bundle configuration changed after region generation")
    products = {"dwi_preproc.mif", "brain_mask.mif", "wmfod.mif", "diffusion_tensor.mif"}
    if {p.name for p in regions.dwi_dir.iterdir()} != products:
        raise ValueError("Unexpected FWT diffusion products")
    for path in (regions.scale3, regions.aparc_aseg, regions.fa, *regions.dwi_dir.iterdir()):
        _require(path)
    for group in _products(regions):
        for path in group:
            _require(path)
    prefix = regions.fa.parent.name.removesuffix("_prep")
    for folder in (regions.output / f"{prefix}_TCKs_output", regions.output / f"{prefix}_TCKs_prep",
                   regions.fa.parent / "fixel_metrics"):
        if folder.exists() or folder.is_symlink():
            raise FileExistsError("FWT tracking requires a fresh workspace")


def _launch(regions, branch, protocol, targets):
    _validate_request(protocol)
    _check_handoff(regions, branch, targets)
    # Leaving -f unset selects mode 2 with alpha 0.48. Explicit -f 2 uses
    # 0.38 at this revision. The script has no default for -a.
    branch.record(kul_fwt_revision=KUL_FWT_REVISION,
                  tracking_mode=1, algorithm=ALGORITHM, requested_fibers=targets,
                  filtering={"source": "FWT default", "mode": 2, "alpha": 0.48})
    with _driver_directory() as driver, _script_directory(branch.work, names=("regions",)) as cwd:
        log = branch.command(TCK_DRIVER, *fwt_arguments(regions, cwd, protocol.cores),
                             "-T", 1, "-a", ALGORITHM, cwd=cwd,
                             capture_stdout=True, path_prepend=driver)
        (branch.out / "tracking.log").write_bytes(log)
        return log, cwd / "regions"


def _finals(regions):
    prefix = regions.fa.parent.name.removesuffix("_prep")
    root = regions.output / f"{prefix}_TCKs_output"
    expected = {name: root / f"{name}_output" / f"{name}_fin_BT_{ALGORITHM}.tck"
                for name in regions.targets}
    # Ignore intermediates, template-space siblings and their QQ derivatives.
    # Never choose between competing native finals by traversal order.
    candidates = {p for p in root.rglob("*_fin_*.tck") if "_inMNI" not in p.name}
    if candidates != set(expected.values()):
        raise ValueError("Missing, conflicting or wrong-side KUL final tractograms")
    for path in expected.values():
        _require(path)
    if len({(p.stat().st_dev, p.stat().st_ino) for p in expected.values()}) != len(expected):
        raise ValueError("KUL bundles cannot share the same final file")
    return expected


def _native_trace(log, alias, regions, finals, targets):
    """Verify FWT's echoed commands, using the paths visible during the run."""
    def local(path):
        return str(alias / path.relative_to(regions.output.parent))

    commands = [line.split() for line in log.decode(errors="replace").splitlines()
                if line.startswith(("tckgen ", "scil_", "tcktransform ", FBC + " "))]
    fa = local(regions.fa)
    fod = local(regions.dwi_dir / "wmfod.mif")
    for name, path in finals.items():
        def product(stage):
            return local(path.with_name(f"{name}_{stage}_BT_{ALGORITHM}.tck"))

        initial = product("initial")
        generated = [i for i, cmd in enumerate(commands) if cmd[0] == "tckgen" and cmd[-1] == initial]
        if len(generated) != 1:
            return False
        index = generated[0]
        cmd = commands[index]
        includes = [local(regions.rois / f"{name}_VOIs" / f"{name}_{role}" /
                          f"{name}_{role}_bin.nii.gz") for role in inclusion_roles(name)]
        if [v for k, v in pairwise(cmd) if k == "-include"] != includes:
            raise ValueError(f"Incorrect tracking regions for {name}")
        if [v for k, v in pairwise(cmd) if k == "-select"] != [str(targets[name])]:
            raise ValueError(f"Incorrect requested streamline count for {name}")
        if cmd[-2] != fod or ("-algorithm", ALGORITHM) not in pairwise(cmd):
            return False

        # OR and OT take the FBC path. Both paths smooth in the FA frame
        # and warp only separate _inMNI copies.
        if name.startswith(("OR_", "OT_")):
            chain = (
                (FBC, initial, product("filt1")),
                ("scil_tractogram_smooth", product("filt1"), local(path)),
            )
        else:
            chain = (
                ("scil_tractogram_filter_by_roi", initial, product("filt1")),
                ("scil_tractogram_detect_loops", product("filt1"), product("filt2")),
                ("scil_bundle_reject_outliers", product("filt2"), product("filt3")),
                ("scil_tractogram_smooth", product("filt3"), local(path)),
            )
        for tool, source, output in chain:
            matching = [i for i, cmd in enumerate(commands) if cmd[0] == tool and output in cmd]
            if len(matching) != 1 or matching[0] <= index:
                return False
            index = matching[0]
            cmd = commands[index]
            if tool == FBC:
                if cmd != [FBC, "-i", source, "-r", fa, "-o", output]:
                    return False
            elif ("--reference", fa) not in pairwise(cmd) or (source, output) not in pairwise(cmd):
                return False
        chain_files = {initial, *(output for _, _, output in chain)}
        if any(cmd[0] == "tcktransform" and cmd[-1] in chain_files for cmd in commands):
            return False
    return True


def _count(path, requested, reference):
    try:
        tck = nib.streamlines.TckFile.load(str(path))
    except (HeaderError, DataError, ValueError, IndexError, OSError) as exc:
        raise ValueError(f"Unreadable KUL tractogram {path.name}") from exc
    lines = tck.streamlines
    if not len(lines) or len(lines) > requested or int(tck.header.get("count", len(lines))) != len(lines):
        raise ValueError(f"Empty or inconsistent KUL streamline count for {path.name}")
    if reference is not None:
        check_tracks(lines, reference)
    elif any(len(line) < 2 or not np.isfinite(line).all() for line in lines):
        raise ValueError("Degenerate or non-finite KUL tractogram")
    return len(lines)


def _publish(exam, branch, regions, names, targets, log, alias):
    finals = _finals(regions)
    native = _native_trace(log, alias, regions, finals, targets)
    reference = None
    if native:
        reference = load_image(exam.mean_b0, (3,))
        same_grid(load_image(regions.fa, (3,)), reference)
    destination = branch.out / ("native" if native else "unresolved")
    pending = branch.work / "tracking_pending"
    pending.mkdir()
    paths, counts = {}, {}
    for name, target in zip(names, targets, strict=True):
        path = pending / f"{name}.tck"
        shutil.copyfile(finals[target], path)
        counts[name] = _count(path, targets[target], reference)
        paths[name] = destination / path.name
    pending.rename(destination)
    evidence = (f"KUL_FWT {KUL_FWT_REVISION}", "tracking.log records native WM FOD and FA-referenced filters",
                "FA grid matches prepared mean b0") if native else ()
    result = BranchResult("kul", paths, "native_dwi" if native else None,
                          exam.mean_b0 if native else None, frame_evidence=evidence)
    branch.record(state="complete", tracking="complete", streamlines=counts,
                  space=result.source_space or "unresolved", frame_evidence=list(evidence))
    return result


def run_kul(exam: PreparedExam, branch, *, bundles, protocol: Protocol,
            subject=None, session=None) -> BranchResult:
    """Run the KUL branch from the shared acquisition through filtered bundles."""
    _validate_request(protocol)
    if isinstance(bundles, str):
        raise ValueError("Expected individual bundle names")
    names = tuple(bundles)
    targets = protocol.kul_targets(names)
    if branch.status["state"] != "pending":
        raise FileExistsError("KUL requires a fresh branch workspace")
    branch.record(state="running", bundles=list(names), kul_bundle_ids=dict(zip(names, targets)))
    labels = dict(protocol=protocol, subject=subject, session=session)
    try:
        anatomy = prepare_anatomy(exam, branch, **labels)
        graft = prepare_graft(anatomy, branch, **labels)
        parcellation = prepare_parcellation(graft, branch, protocol=protocol)
        model = prepare_model(exam, branch, protocol=protocol)
        regions = prepare_regions(exam, model, parcellation, branch, bundles=names, **labels)
        branch.record(stage="tracking", tracking="running")
        log, alias = _launch(regions, branch, protocol, targets)
        return _publish(exam, branch, regions, names, targets, log, alias)
    except Exception as exc:
        updates = {"tracking": "failed"} if branch.status.get("stage") == "tracking" else {}
        branch.record(state="failed", error=branch.status.get("error", type(exc).__name__), **updates)
        raise
