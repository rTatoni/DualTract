# SPDX-License-Identifier: MPL-2.0
"""Bundle regions for KUL-Radneuron's KUL_FWT, pinned in setup/compat.py."""
from pathlib import Path
import re
import shutil

import numpy as np

from .inputs import file_digest, load_image, load_structural, same_grid
from .kul_anatomy import _labels, _script_directory
from .kul_parcellation import parcellation_paths
from .kul_bundles import KUL_BUNDLES
from .protocol import Protocol
from .records import KulModel, KulParcellation, KulRegions, PreparedExam


KUL_FWT_REVISION = "f3c95d95c40cdf4fee91d4f425bd095069bbef4e"
VOI_DRIVER = "KUL_FWT_make_VOIs.sh"
VOI_SHA256 = "55b3bdb40d0534c9f48f34c23322503f44c619766f0713a4721b50e67e75b9d4"


def _check_driver():
    # FWT itself uses 'which' to locate its template directory.
    driver = shutil.which(VOI_DRIVER)
    if not driver or file_digest(Path(driver)) != VOI_SHA256:
        raise ValueError(f"Expected {VOI_DRIVER} from KUL_FWT {KUL_FWT_REVISION}")
    # The installer links the VOI script and template directory. Upstream
    # 'find' does not descend into a symlink passed as its starting directory.
    root = Path(driver).resolve().parent
    if not re.fullmatch(r"[a-zA-Z0-9_./-]+", str(root)):
        raise ValueError("FWT requires a shell-safe installation path")
    templates = (root / "KUL_FWT_templates").resolve(strict=True)
    for name in ("FreeSurferColorLUT.txt", "fs_default.txt"):
        _require((root / name).resolve(strict=True))
    for name in ("UKBB_BStem_VOIs_comb", "JHU_WM_labels", "Juelich_GNs_inMNI", "Manual_VOIs",
                 "PD25_hist_1mm_RLinMNI", "SUIT_atlas_inMNI", "RL_hemi_masks"):
        _require(templates / f"{name}.nii.gz")
    for name in ("T1_preunbiased.nii.gz", "T1_UKBB_brain_mask.nii.gz"):
        _unique(templates / name, name)
    return root


def config_bytes(targets):
    return "".join(f"{name},{count}\n" for name, count in targets.items()).encode("ascii")


def _write_config(path, targets):
    with path.open("xb") as stream:
        stream.write(config_bytes(targets))


def _require(path):
    if not path.is_file() or path.resolve() != path or not path.stat().st_size:
        raise ValueError(f"Missing, linked or empty FWT input {path.name}")


def _unique(path, pattern):
    _require(path)
    if list(path.parent.rglob(pattern)) != [path]:
        raise ValueError(f"Ambiguous FWT input {path.name}")


def _check_anatomy(parcellation, work, relative, prefix, participant, session):
    expected, products = parcellation_paths(work / "parcellation/derivatives", relative, prefix)
    if parcellation != expected:
        raise ValueError("FWT parcellation does not match the branch, participant or session")
    for path in products:
        pattern = path.name.replace(prefix, "*", 1) if path.parent == expected.scale3.parent else path.name
        _unique(path, pattern)

    # Existing segmentations are optional. If absent FWT builds them in
    # the private FreeSurfer copy, reading the original recon-all products.
    mri = expected.aparc_aseg.parent
    lobes = mri / f"sub-{participant}{session or ''}_lobes.mgz"
    fornix = mri / f"{prefix}_Fx_aseg.mgz"
    for path in (lobes, fornix):
        if any(mri.rglob(path.name)):
            _unique(path, path.name)
    if not fornix.exists():
        _require(mri / "aseg.auto_noCCseg.mgz")
    if not lobes.exists():
        for side in ("lh", "rh"):
            _require(mri.parent / "label" / f"{side}.aparc.annot")
            for surface in ("white", "pial"):
                _require(mri.parent / "surf" / f"{side}.{surface}")


def _check_links(source):
    # Preserve internal relative links, never give the driver a write path
    # through an absolute or escaping FreeSurfer link.
    for path in source.rglob("*"):
        if path.is_symlink() and (path.readlink().is_absolute()
                                  or not path.resolve(strict=True).is_relative_to(source)):
            raise ValueError("Unsafe link in FWT anatomical input")


def _stage(model, parcellation, work, participant, session, targets):
    relative = Path("sub-" + participant)
    if session:
        relative /= "ses-" + session
    prefix = "_".join(relative.parts)
    folder = work / "model/fwt"
    files = (model.dwi, model.mask, model.wmfod, model.tensor)
    names = ("dwi_preproc.mif", "brain_mask.mif", "wmfod.mif", "diffusion_tensor.mif")
    if tuple(folder / name for name in names) != files or set(folder.iterdir()) != set(files):
        raise ValueError("Missing or ambiguous FWT diffusion products")
    for path in files:
        _require(path)
    _check_anatomy(parcellation, work, relative, prefix, participant, session)
    cmp = parcellation.cmp / relative
    fs = parcellation.freesurfer / prefix
    _check_links(cmp)
    _check_links(fs)

    root = work / "regions"
    root.mkdir(mode=0o700)
    # FWT runs find on the config parent. Make that a real directory
    # even when the safe working directory aliases the regions root.
    config = root / "config/bundles.csv"
    config.parent.mkdir()
    _write_config(config, targets)
    dwi = root / relative / "dwi"
    dwi.mkdir(parents=True)
    for path in files:
        shutil.copyfile(path, dwi / path.name)
    staged, _ = parcellation_paths(root, relative, prefix)
    shutil.copytree(cmp, staged.cmp / relative, symlinks=True)
    shutil.copytree(fs, staged.freesurfer / prefix, symlinks=True)
    output = root / f"{prefix}_KUL_FWT_output"
    return KulRegions(participant, session, tuple(targets), config, dwi, staged.scale3,
                      staged.aparc_aseg, output, output / f"{prefix}_VOIs",
                      output / f"{prefix}_prep/fa.nii.gz")


def fwt_arguments(regions, cwd, cores):
    """Rebase the same files on the safe working directory for both FWT drivers."""
    def local(path):
        return cwd / "regions" / path.relative_to(regions.output.parent)

    session = ("-s", regions.session) if regions.session else ()
    return ("-p", regions.participant, *session, "-M", local(regions.scale3),
            "-F", local(regions.aparc_aseg), "-c", local(regions.config),
            "-d", local(regions.dwi_dir), "-o", local(regions.output), "-n", cores)


def _tracking_masks(bundle, prep, prefix, custom):
    """Match make_bundle's tracking mask and additional anatomical constraints."""
    side = bundle.rsplit("_", 1)[-1]
    opposite = "RT" if side == "LT" else "LT"
    cerebellar = bundle.startswith(("ICP_", "MCP_", "DRT_"))
    reduced = cerebellar or "AF_" in bundle or "OR_" in bundle
    suffix = "minCSF" if reduced else "Warped"
    yield prep / f"{prefix}_T1bm_MSinFA_{suffix}.nii.gz"
    if cerebellar:
        yield prep / f"{prefix}_MSBP_CSF_mask.nii.gz"
    if bundle.startswith(("CST_", "M1_CST_", "PyT_", "ML_")):
        yield custom / "BStemr_custom.nii.gz"
    if side != "Comm" and not bundle.startswith("Fx_"):
        yield custom / f"cerebrum_hemi_{opposite}_X_wv.nii.gz"
    if bundle.startswith(("ICP_", "MCP_")):
        yield custom / f"cerebrum_hemi_{side}_X_wv.nii.gz"
        yield custom / f"cerebellum_{opposite}_X.nii.gz"
    elif bundle.startswith("DRT_"):
        yield custom / f"cerebellum_{side}_X.nii.gz"
    else:
        yield custom / "cerebellum_Bil_X.nii.gz"


def inclusion_roles(bundle):
    return tuple(f"incs{i}" for i in range(1, KUL_BUNDLES[bundle].inclusions + 1))


def _products(regions):
    prep = regions.fa.parent
    prefix = prep.name.removesuffix("_prep")
    rois = regions.rois
    custom = rois / "custom_VOIs"
    masks = []
    maps = []
    other = [prep / f"FS_2_UKBB_{regions.participant}_inv_4TCKs.mif"]
    # FWT also resamples the combined inclusion map and fixel metrics.
    for transform in ("FS_2_UKBB", "fa_2_UKBB_vFS"):
        stem = f"{transform}_{prefix.removeprefix('sub-')}"
        other.extend(prep / f"{stem}_{suffix}" for suffix in ("0GenericAffine.mat", "1Warp.nii.gz"))
    for bundle in regions.targets:
        masks.extend(_tracking_masks(bundle, prep, prefix, custom))
        other.append(rois / f"{bundle}_VOIs.done")
        for role in (*inclusion_roles(bundle), "excs"):
            name = f"{bundle}_{role}"
            directory = rois / f"{bundle}_VOIs" / name
            masks.append(directory / f"{name}_bin.nii.gz")
            maps.append(directory / f"{name}_map.nii.gz")
            other.append(rois / f"{bundle}_VOIs_inMNI" / f"{name}_map_inMNI.nii.gz")
    return list(dict.fromkeys(masks)), maps, other


def _generate(regions, branch, cores, reference, driver_dir):
    masks, maps, other = _products(regions)
    outputs = [regions.fa, *masks, *maps, *other]
    with _script_directory(branch.work, names=("regions",)) as cwd:
        # The shell launches background jobs that inherit stdout. Drain their
        # pipe to EOF before checking products or removing directory aliases.
        log = branch.command(VOI_DRIVER, *fwt_arguments(regions, cwd, cores), cwd=cwd,
                             outputs=outputs, capture_stdout=True, path_prepend=driver_dir,
                             env_overrides={"SUBJECTS_DIR": str(cwd / "regions/freesurfer")})
        (branch.out / "regions.log").write_bytes(log)
    if any(path.resolve() != path for path in outputs):
        raise ValueError("Unexpected link in FWT region outputs")
    same_grid(load_structural(regions.fa, "FA"), reference)
    for path in maps:
        same_grid(load_structural(path, "FWT region map"), reference)
    for path in masks:
        image = load_image(path, (3,))
        same_grid(image, reference)
        values = np.asarray(image.dataobj)
        if not np.isin(values, (0, 1)).all() or not values.any() or values.all():
            raise ValueError(f"Invalid FWT region mask {path.name}")


def prepare_regions(exam: PreparedExam, model: KulModel, parcellation: KulParcellation,
                    branch, *, bundles, protocol: Protocol, subject=None, session=None) -> KulRegions:
    """Generate bundle VOIs without changing the model or original parcellation."""
    participant, session = _labels(subject, session)
    if protocol.method not in ("kul", "both") or type(protocol.cores) is not int or protocol.cores < 1:
        raise ValueError("Expected a KUL branch with a positive core budget")
    if "regions" in branch.status:
        raise FileExistsError("FWT regions require a fresh workspace")
    targets = protocol.kul_targets(bundles)
    branch.record(state="running", stage="regions", regions="running",
                  kul_fwt_revision=KUL_FWT_REVISION, kul_targets=targets)
    try:
        reference = load_structural(exam.mean_b0, "mean b0")
        driver_dir = _check_driver()
        regions = _stage(model, parcellation, branch.work, participant, session, targets)
        _generate(regions, branch, protocol.cores, reference, driver_dir)
    except Exception as exc:
        branch.record(state="failed", regions="failed",
                      error=branch.status.get("error", type(exc).__name__))
        raise
    branch.record(regions="complete", region_grid="prepared DWI")
    return regions
