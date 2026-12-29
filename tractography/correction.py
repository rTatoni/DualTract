# SPDX-License-Identifier: MPL-2.0
"""Shared historical paired diffusion correction."""
from dataclasses import dataclass
from math import isclose, isfinite
from pathlib import Path

from .inputs import gradients, load_image, mean_reference, metadata, same_grid, sidecar
from .protocol import KUL_ANATOMY
from .records import ConvertedExam, PreparedExam


# Match the installed MRtrix dwiextract -bzero / dwifslpreproc default.
B0_MAX = 10.0
HISTORICAL_STEPS = ("dwidenoise", "mrdegibbs", "dwifslpreproc -rpe_pair")


@dataclass(frozen=True)
class PairedAcquisition:
    phase_encoding: str
    readout_seconds: float
    primary_b0: tuple[int, ...]
    reverse_b0: tuple[int, ...]

    @staticmethod
    def pair_command(*, cleaned_primary_mean: Path, reverse_mean: Path, pair: Path):
        """TOPUP expects the first volume to have the primary DWI phase encoding."""
        return ("mrcat", cleaned_primary_mean, reverse_mean, pair, "-axis", "3")

    def correction_options(self, pair: Path, cores: int):
        """Historical dwifslpreproc arguments for the validated acquisition."""
        if type(cores) is not int or cores < 1:
            raise ValueError("Expected a positive core budget")
        return (
            "-pe_dir", self.phase_encoding, "-readout_time", str(self.readout_seconds),
            "-rpe_pair", "-se_epi", pair,
            "-topup_options", f" --nthr={cores}",
            "-eddy_options", f" --slm=linear --data_is_shelled --nthr={cores}",
        )


def _seconds(value):
    if type(value) not in (int, float) or not isfinite(value) or value <= 0:
        raise ValueError("Expected a finite positive total readout time in seconds")
    return float(value)


def _encoding(primary, reverse, pe_dir, readout):
    forward, backward = metadata(primary), metadata(reverse)
    if not isinstance(forward, dict) or not isinstance(backward, dict):
        raise ValueError("Expected BIDS acquisition metadata objects")
    pe = forward.get("PhaseEncodingDirection", pe_dir)
    if pe not in ("i", "i-", "j", "j-", "k", "k-"):
        raise ValueError("Provide a primary BIDS PhaseEncodingDirection or --pe-dir")
    if pe_dir is not None and pe_dir != pe:
        raise ValueError("Phase encoding conflicts with the primary sidecar")
    opposite = pe[0] if pe.endswith("-") else pe + "-"
    if backward.get("PhaseEncodingDirection") != opposite:
        raise ValueError("Historical correction requires explicit opposite reverse phase encoding")

    seconds = _seconds(forward.get("TotalReadoutTime", readout))
    if readout is not None and not isclose(seconds, _seconds(readout), rel_tol=1e-5):
        raise ValueError("Requested readout conflicts with the primary sidecar")
    if not isclose(seconds, _seconds(backward.get("TotalReadoutTime")), rel_tol=1e-5):
        raise ValueError("Primary and reverse readout times must match")
    return pe, seconds


def _reverse_indices(path, image):
    bval, bvec = sidecar(path, ".bval"), sidecar(path, ".bvec")
    if not bval.exists():
        if bvec.exists() or (image.ndim == 4 and image.shape[3] > 1):
            raise ValueError("Reverse acquisition requires matching b-values")
        # A dedicated single-volume reverse b0 reference has no gradient table.
        return (0,)
    refs = gradients(image, bval, bvec if bvec.exists() else None,
                     b0_max=B0_MAX, allow_b0_only=True)
    return tuple(map(int, refs))


def validate_pair(exam: ConvertedExam, *, pe_dir=None, readout=None) -> PairedAcquisition:
    """Check both inputs without editing images or launching imaging tools."""
    primary, reverse = exam.images.get("dwi"), exam.images.get("reverse")
    if not primary or not reverse or not primary.is_file() or not reverse.is_file():
        raise ValueError("Historical correction requires a primary DWI and a reverse reference")
    if primary.samefile(reverse):
        raise ValueError("Historical correction requires distinct primary and reverse images")
    pe, seconds = _encoding(primary, reverse, pe_dir, readout)
    image = load_image(primary, (4,))
    reference = load_image(reverse, (3, 4))
    same_grid(reference, image)
    primary_b0 = gradients(image, exam.bval, exam.bvec, b0_max=B0_MAX)
    reverse_b0 = _reverse_indices(reverse, reference)
    return PairedAcquisition(pe, seconds, tuple(map(int, primary_b0)), reverse_b0)


def correct_raw(exam: ConvertedExam, shared, *, cores: int, pe_dir=None,
                readout=None) -> PreparedExam:
    """Prepare one paired acquisition in UnifiedRun.shared for either or both methods."""
    plan = validate_pair(exam, pe_dir=pe_dir, readout=readout)
    primary = exam.images["dwi"]
    native_t1 = exam.images.get("t1")
    if native_t1 is None:
        raise ValueError("Shared preparation requires a native T1")
    load_image(native_t1, (3,))

    work = shared.work / "correction"
    pair = work / "b0_pair.mif"
    options = plan.correction_options(pair, cores)
    # Reserve the entire product before writing even the first intermediate.
    # A previous attempt, including a partial one, must never be overwritten.
    work.mkdir(mode=0o700, exist_ok=False)
    shared.record(stage="correction", correction="paired", phase_encoding=plan.phase_encoding,
                  readout_seconds=plan.readout_seconds)
    reverse_mean = work / "reverse_mean.nii.gz"
    mean_reference(load_image(exam.images["reverse"], (3, 4)), plan.reverse_b0, reverse_mean)

    threads = ("-nthreads", str(cores))
    raw, denoised, clean = work / "raw.mif", work / "denoised.mif", work / "clean.mif"
    shared.command("mrconvert", primary, raw, "-fslgrad", exam.bvec, exam.bval,
                   *threads, outputs=[raw])
    shared.command("dwidenoise", raw, denoised, *threads, outputs=[denoised])
    shared.command("mrdegibbs", denoised, clean, *threads, outputs=[clean])

    refs, primary_mean = work / "primary_b0.mif", work / "primary_mean.mif"
    shared.command("mrconvert", clean, refs, "-coord", "3", ",".join(map(str, plan.primary_b0)),
                   *threads, outputs=[refs])
    shared.command("mrmath", refs, "mean", primary_mean, "-axis", "3", *threads,
                   outputs=[primary_mean])
    shared.command(*plan.pair_command(cleaned_primary_mean=primary_mean,
                                      reverse_mean=reverse_mean, pair=pair),
                   *threads, outputs=[pair])

    corrected = work / "corrected.mif"
    nifti = work / "corrected.nii.gz"
    bvec, bval = sidecar(nifti, ".bvec"), sidecar(nifti, ".bval")
    # MRtrix 3.0.8 treats every program in its bin directory as an MRtrix
    # command. In the shared Conda prefix, -nthreads leaks into FSL commands.
    shared.command("dwifslpreproc", clean, corrected, *options, outputs=[corrected],
                   env_overrides={"MRTRIX_NTHREADS": str(cores), "OMP_NUM_THREADS": str(cores)})
    shared.command("mrconvert", corrected, nifti, "-export_grad_fsl", bvec, bval,
                   *threads, outputs=[nifti, bvec, bval])

    # Use the exported gradient table and corrected voxels for the common reference.
    original = load_image(primary, (4,))
    image = load_image(nifti, (4,))
    if image.shape[3] != original.shape[3]:
        raise ValueError("Paired correction changed the primary DWI volume count")
    same_grid(image, original)
    indices = gradients(image, bval, bvec, b0_max=B0_MAX)
    mean_b0 = work / "mean_b0.nii.gz"
    mean_reference(image, indices, mean_b0)
    return corrected_exam(exam, work)


def corrected_exam(exam, work):
    """The fixed paired correction output layout, also used for verification."""
    return PreparedExam(
        corrected_mif=work / "corrected.mif", corrected_nifti=work / "corrected.nii.gz",
        bval=work / "corrected.bval", bvec=work / "corrected.bvec",
        mean_b0=work / "mean_b0.nii.gz", native_t1=exam.images["t1"], source_ids=exam.source_ids,
        corrections=HISTORICAL_STEPS,
        kul_anatomy={role: exam.images[role] for role in KUL_ANATOMY if role in exam.images},
    )
