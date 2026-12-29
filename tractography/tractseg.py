# SPDX-License-Identifier: MPL-2.0
"""TractSeg reconstruction in the input diffusion space."""
import os
import shutil
import tempfile
from pathlib import Path

import nibabel as nib

from .correction import B0_MAX
from .inputs import check_tracks, gradients, load_image, load_structural, same_grid
from .protocol import Protocol, validate_bundles
from .records import BranchResult, PreparedExam


def track_bundles(run, image, *, mean_b0, bval, bvec, bundles, fibers, tractseg_image, cores):
    """Estimate peaks once, then segment and track the requested bundles."""
    folder = run.work / "tracking"
    folder.mkdir()
    nib.save(image, folder / "input.nii.gz")
    shutil.copyfile(bvec, folder / "input.bvec")
    shutil.copyfile(bval, folder / "input.bval")
    prefix = []
    mask_options = ()
    if tractseg_image:
        prefix = ["docker", "run", "--rm", "--user", f"{os.getuid()}:{os.getgid()}",
                  "-v", f"{folder}:/data", "-w", "/data", tractseg_image]
    else:
        # TractSeg's fallback sends the entire DWI to BET, which silently
        # selects volume zero on older FSL versions. Use the actual 3D b0 mean.
        mask = folder / "nodif_brain_mask.nii.gz"
        run.command("bet", mean_b0, "nodif_brain", "-f", "0.3", "-g", "0", "-m", "-n",
                    cwd=folder, outputs=[mask])
        same_grid(load_structural(mask, "brain mask"), image)
        mask_options = ("--brain_mask", mask.name)
    cpu_options = ("--nr_cpus", cores)
    masks = [folder / "bundle_segmentations" / f"{b}.nii.gz" for b in bundles]
    endings = [folder / "endings_segmentations" / f"{b}_{side}.nii.gz"
               for b in bundles for side in ("b", "e")]
    toms = [folder / "TOM" / f"{b}.nii.gz" for b in bundles]
    peaks = folder / "peaks.nii.gz"
    # --raw_diffusion_input estimates peaks from DWI. Keep --preprocess off
    # so TractSeg never moves the supplied acquisition to another space.
    run.command(*prefix, "TractSeg", "-i", "input.nii.gz", "-o", ".",
                "--raw_diffusion_input", "--bvals", "input.bval", "--bvecs", "input.bvec",
                "--output_type", "tract_segmentation", *mask_options, *cpu_options, cwd=folder,
                outputs=[peaks, *masks])
    peak_img = load_image(peaks, (4,))
    same_grid(peak_img, image)
    if peak_img.shape[3] != 9:
        raise ValueError("Expected three 3D peak vectors per voxel")
    predict = [*prefix, "TractSeg", "-i", peaks.name, "-o", ".", "--output_type"]
    run.command(*predict, "endings_segmentation", *cpu_options, cwd=folder, outputs=endings)
    weights = os.environ.get("TRACTSEG_WEIGHTS_DIR")
    if weights and not tractseg_image:
        # TractSeg 2.10 looks up TOM weights in ~/.tractseg even when the
        # downloader and the other networks use TRACTSEG_WEIGHTS_DIR.
        with tempfile.TemporaryDirectory(dir=folder) as home:
            (Path(home) / ".tractseg").symlink_to(Path(weights).resolve(strict=True),
                                                  target_is_directory=True)
            run.command(*predict, "TOM", *cpu_options, cwd=folder, outputs=toms,
                        env_overrides={"HOME": home})
    else:
        run.command(*predict, "TOM", *cpu_options, cwd=folder, outputs=toms)
    tracks = [folder / "tracks" / (name + ".tck") for name in bundles]
    run.command(*prefix, "Tracking", "-i", peaks.name, "-o", ".", "--tracking_dir", "tracks",
                "--tracking_format", "tck", "--bundles", ",".join(bundles),
                "--nr_fibers", fibers, *cpu_options, cwd=folder, outputs=tracks)
    return tracks


def _publish_native(branch, names, tracks, reference):
    """Validate all requested scanner-space TCKs before exposing the native set."""
    pending = branch.work / "native_pending"
    pending.mkdir()
    native = branch.out / "native"
    paths = {}
    counts = {}
    for name, path in zip(names, tracks, strict=True):
        if path.is_symlink() or path.name != f"{name}.tck":
            raise ValueError(f"Unexpected TractSeg output for {name}")
        lines = nib.streamlines.load(str(path)).streamlines
        check_tracks(lines, reference)
        counts[name] = len(lines)
        path.rename(pending / path.name)
        paths[name] = native / path.name
    pending.rename(native)
    return paths, counts


def run_tractseg(exam: PreparedExam, branch, *, bundles, protocol: Protocol) -> BranchResult:
    """Run TractSeg on the corrected NIfTI and its matching FSL gradients."""
    if protocol.method not in ("tractseg", "both"):
        raise ValueError("TractSeg was not requested")
    validate_bundles(bundles)
    names = tuple(bundles)
    if any(type(n) is not int or n < 1 for n in (protocol.tractseg_fibers, protocol.cores)):
        raise ValueError("Expected positive TractSeg fiber and CPU counts")
    if protocol.tractseg_image is not None and (
        not protocol.tractseg_image.strip() or protocol.tractseg_image.startswith("-")
    ):
        raise ValueError("Invalid TractSeg image name")
    if (branch.out / "native").exists() or (branch.work / "tracking").exists():
        raise FileExistsError("TractSeg requires a fresh branch workspace")

    branch.record(state="running", bundles=list(names), requested_fibers=protocol.tractseg_fibers)
    try:
        image = load_image(exam.corrected_nifti, (4,))
        gradients(image, exam.bval, exam.bvec, b0_max=B0_MAX)
        reference = load_image(exam.mean_b0, (3,))
        same_grid(reference, image)
        tracks = track_bundles(branch, image, mean_b0=exam.mean_b0,
                               bval=exam.bval, bvec=exam.bvec, bundles=names,
                               fibers=protocol.tractseg_fibers, tractseg_image=protocol.tractseg_image,
                               cores=protocol.cores)
        paths, counts = _publish_native(branch, names, tracks, reference)
    except Exception as exc:
        if branch.status["state"] != "failed":
            branch.record(state="failed", error=type(exc).__name__)
        raise

    result = BranchResult(method="tractseg", bundles=paths, source_space="native_dwi",
                          reference=exam.mean_b0)
    branch.record(state="complete", space=result.source_space, streamlines=counts)
    return result
