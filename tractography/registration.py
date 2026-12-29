# SPDX-License-Identifier: MPL-2.0
"""Historical ANTs rigid registration."""
from dataclasses import dataclass
from functools import cached_property
from pathlib import Path
from typing import TYPE_CHECKING

import numpy as np

from .inputs import load_structural, same_grid
from .records import PreparedExam

if TYPE_CHECKING:
    from .workflow import Run


def _reference(path, role):
    image = load_structural(path, role)
    # ITK and NIfTI readers can select different coded transforms.
    qform, qcode = image.get_qform(coded=True)
    sform, scode = image.get_sform(coded=True)
    if qcode and scode and not np.allclose(qform, sform, rtol=0, atol=1e-3):
        raise ValueError(f"Ambiguous {role} spatial reference")
    return image


def _estimate(exam: PreparedExam, stage, cores: int):
    """Estimate the native T1 -> mean b0 image sampling map in ITK LPS mm."""
    if type(cores) is not int or cores < 1:
        raise ValueError("Registration requires a positive core count")
    fixed = _reference(exam.native_t1, "native T1")
    _reference(exam.mean_b0, "mean b0")

    # The historical shell wrapper splits its command on whitespace. Only
    # supply simple local names, even if the original paths contain spaces.
    def link(source, name):
        local = stage.work / (name + (".nii.gz" if source.name.endswith(".gz") else ".nii"))
        local.symlink_to(source.resolve(strict=True))
        return local.name

    t1 = link(exam.native_t1, "native_T1")
    b0 = link(exam.mean_b0, "mean_b0")
    affine = stage.work / "rigid_0GenericAffine.mat"
    overlay = stage.work / "rigid_Warped.nii.gz"
    stage.record(state="running", stage="rigid", fixed="native_t1", moving="mean_b0",
                 sampling_map="native_t1 -> native_dwi (LPS mm)", cores=cores)
    stage.command("antsRegistrationSyN.sh", "-d", "3", "-f", t1, "-m", b0,
                  "-o", "rigid_", "-t", "r", "-n", cores, outputs=[affine, overlay])
    expected = {affine, overlay, stage.work / "rigid_InverseWarped.nii.gz"}
    if set(stage.work.glob("rigid_*")) - expected:
        raise ValueError("Ambiguous ANTs registration products")
    itk = stage.work / "rigid_itk.txt"
    stage.command("ConvertTransformFile", "3", affine.name, itk.name, outputs=[itk])
    return fixed, itk, overlay


def forward_ras(itk: Path) -> np.ndarray:
    """Convert one ANTs resampling affine to a native DWI -> T1 point map.

    ANTs samples the moving b0 at the location of each fixed T1 voxel.
    In LPS millimetres this pull map is y = R(x - c) + c + t. ITK stores
    row-major R and translation t in Parameters, centre c in FixedParameters.
    Conjugate by the RAS/LPS axis flip, then invert for moving points. Both
    frames are physical, so neither image's voxel affine belongs in this map.
    """
    lines = [line.strip() for line in itk.read_text().splitlines() if line.strip()]
    if (len(lines) != 5 or lines[:2] != ["#Insight Transform File V1.0", "#Transform 0"]
            or lines[2] not in ("Transform: AffineTransform_double_3_3",
                                "Transform: AffineTransform_float_3_3")):
        raise ValueError("Expected exactly one ITK 3D affine transform")

    def values(line, field, count):
        key, _, content = line.partition(":")
        numbers = np.array(content.split(), dtype=float)
        if key != field or numbers.size != count or not np.isfinite(numbers).all():
            raise ValueError(f"Invalid ITK {field}")
        return numbers

    params = values(lines[3], "Parameters", 12)
    centre = values(lines[4], "FixedParameters", 3)
    rotation = params[:9].reshape(3, 3)
    if (not np.allclose(rotation.T @ rotation, np.eye(3), rtol=0, atol=1e-5)
            or not np.isclose(np.linalg.det(rotation), 1, rtol=0, atol=1e-5)):
        raise ValueError("Expected a proper rigid transform")

    pull = np.eye(4)
    pull[:3, :3] = rotation
    pull[:3, 3] = params[9:] + centre - rotation @ centre
    flip = np.diag([-1., -1., 1., 1.])
    pull = flip @ pull @ flip
    forward = np.linalg.inv(pull)
    if (not np.isfinite(forward).all()
            or not np.allclose(pull @ forward, np.eye(4), rtol=0, atol=1e-8)
            or not np.allclose(forward @ pull, np.eye(4), rtol=0, atol=1e-8)):
        raise ValueError("Invalid inverse registration map")
    return forward


@dataclass(frozen=True)
class HistoricalRegistration:
    """One lazy registration per prepared exam, shared by sequential methods."""

    exam: PreparedExam
    stage: "Run"
    cores: int
    verified: bool = False

    @property
    def path(self) -> Path:
        return self.stage.out / "DWI_to_T1.ras_mm.txt"

    @cached_property
    def forward(self) -> np.ndarray:
        """Request only for points verified to share this exam's mean b0 frame."""
        stage = self.stage
        if self.verified:
            matrix = forward_ras(stage.work / "rigid_itk.txt")
            matrix.setflags(write=False)
            return matrix
        if stage.status["state"] != "pending":
            raise RuntimeError("Registration workspace has already been used")
        try:
            fixed, itk, overlay = _estimate(self.exam, stage, self.cores)
            stage.record(stage="validation")
            same_grid(_reference(overlay, "warped mean b0"), fixed)
            matrix = forward_ras(itk)
            matrix.setflags(write=False)
            np.savetxt(self.path, matrix)
            stage.record(state="complete", point_map="native_dwi -> native_t1 (RAS+ mm)",
                         forward=self.path.name, overlay=str(overlay.relative_to(stage.out)),
                         quality_control="visual review required")
            return matrix
        except Exception as exc:
            stage.record(state="failed", error=stage.status.get("error", type(exc).__name__))
            raise
