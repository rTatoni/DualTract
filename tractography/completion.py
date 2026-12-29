# SPDX-License-Identifier: MPL-2.0
"""Private completion records for validated unified products, independent of status."""
from dataclasses import dataclass
import json
from pathlib import Path
from typing import Callable

import nibabel as nib
import numpy as np

from .correction import B0_MAX
from .dicom_export import _validate_study
from .fingerprints import Key, digest
from .inputs import check_tracks, file_digest, gradients, load_image, load_structural, same_grid
from .registration import forward_ras
from .workflow import atomic_json


@dataclass(frozen=True)
class Completion:
    """Use caller-supplied expectations. Never follow paths from a saved record."""

    directory: Path
    stage: str
    key: Key
    files: dict[str, Path]
    validate: Callable[[], None]
    tree: Path | None = None
    metadata: dict | None = None

    @property
    def path(self):
        return self.directory / f"{self.stage}.complete.json"

    @staticmethod
    def details(directory, stage, key):
        """Candidate metadata only. Call verified() before using any products."""
        path = directory / f"{stage}.complete.json"
        if key.reusable and path.is_file() and not path.is_symlink():
            try:
                saved = json.loads(path.read_text())
                if (isinstance(saved, dict) and saved.get("fingerprint") == key.digest
                        and isinstance(saved.get("metadata"), dict)
                        and saved.get("metadata_sha256") == digest(saved["metadata"])):
                    return saved["metadata"]
            except (OSError, ValueError):
                pass
        return None

    def _manifest(self):
        files = dict(self.files)
        if self.tree is not None:
            if not self.tree.is_dir() or self.tree.resolve() != self.tree:
                raise ValueError("Missing or linked output directory")
            for path in self.tree.rglob("*"):
                if path.is_symlink():
                    raise ValueError("Unexpected link in published outputs")
                if not path.is_dir():
                    files[str(path.relative_to(self.directory))] = path
        if not files:
            raise ValueError("No outputs to validate")
        outputs = {}
        for role, path in sorted(files.items()):
            if path is None or path.resolve() != path or not path.is_file() or not path.stat().st_size:
                raise ValueError(f"Missing, linked or empty output for {role}")
            # External preprocessed inputs are re-supplied by the caller.
            relative = (str(path.relative_to(self.directory))
                        if path.is_relative_to(self.directory) else None)
            outputs[role] = {"path": relative, "sha256": file_digest(path)}
        return {"schema": 2, "stage": self.stage, "fingerprint": self.key.digest,
                "metadata": self.metadata, "metadata_sha256": digest(self.metadata),
                "reusable": self.key.reusable, "outputs": outputs}

    def commit(self) -> Key:
        """Return the identity of this validated output set for downstream keys."""
        manifest = self._manifest()
        self.validate()
        atomic_json(self.path, manifest)
        return Key(digest(manifest), self.key.reusable)

    def verified(self) -> Key | None:
        """A missing record, unknown dependency or changed byte is a cache miss."""
        if not self.key.reusable or self.path.is_symlink() or not self.path.is_file():
            return None
        try:
            saved = json.loads(self.path.read_text())
            if not isinstance(saved, dict) or saved.get("fingerprint") != self.key.digest:
                return None
            current = self._manifest()
            if digest(current) != digest(saved):
                return None
            self.validate()
        except (OSError, ValueError, RuntimeError, KeyError, TypeError, IndexError):
            return None
        return Key(digest(current))


DIFFUSION_FIELDS = ("correction", "phase_encoding", "readout_seconds", "drift",
                    "drift_diagnostics", "brain_extraction", "brain_voxels",
                    "hd_bet_device", "bias")


def diffusion_record(shared, exam, key, *, details=None):
    if details is None:
        details = {k: shared.status[k] for k in DIFFUSION_FIELDS if k in shared.status}
    files = {role: getattr(exam, role) for role in
             ("corrected_nifti", "corrected_mif", "bval", "bvec", "mean_b0")}
    if shared.status.get("preprocessing") == "extended":
        work = shared.work / "extended"
        files["drift"] = work / "drift.json"
        if details["drift"]["outcome"] == "applied":
            files["plot"] = work / "drift.svg"
        if details.get("brain_extraction") == "applied":
            files["mask"] = work / "brain_bet.nii.gz"
            files["brain"] = work / "brain.nii.gz"
        if details.get("bias") == "applied":
            files["bias"] = work / "bias_field.nii.gz"

    def validate():
        image = load_image(exam.corrected_nifti, (4,))
        gradients(image, exam.bval, exam.bvec, b0_max=B0_MAX)
        same_grid(load_structural(exam.mean_b0, "mean b0"), image)
        if "drift" in files:
            report = json.loads(files["drift"].read_text())
            if (report["outcome"] not in ("applied", "skipped")
                    or report["outcome"] != details["drift"]["outcome"]):
                raise ValueError("Invalid drift completion")

    return Completion(shared.out, "diffusion", key, files, validate,
                      metadata={"corrections": exam.corrections, "details": details})


def registration_record(registration, key):
    stage = registration.stage
    files = {"forward": registration.path, "affine": stage.work / "rigid_0GenericAffine.mat",
             "itk": stage.work / "rigid_itk.txt", "overlay": stage.work / "rigid_Warped.nii.gz"}
    inverse = stage.work / "rigid_InverseWarped.nii.gz"
    if inverse.exists():
        files["inverse_overlay"] = inverse

    def validate():
        forward = np.loadtxt(files["forward"])
        if forward.shape != (4, 4) or not np.allclose(
                forward, forward_ras(files["itk"]), rtol=0, atol=1e-8):
            raise ValueError("Registration does not match the ITK transform")
        same_grid(load_structural(files["overlay"], "overlay"),
                  load_image(registration.exam.native_t1, (3,)))

    return Completion(stage.out, "registration", key, files, validate)


def tracks_record(branch, result, key, *, aligned=False, counts=None):
    stage = "aligned" if aligned else "native"
    folder = branch.out / stage
    if counts is None:
        counts = (branch.status["aligned"] if aligned else branch.status)["streamlines"]
    suffix = "_T1.tck" if aligned else ".tck"
    expected = {name: folder / (name + suffix) for name in counts}

    def validate():
        if (not expected or result.method != branch.out.name or result.bundles != expected
                or not result.source_space or result.source_space in ("unknown", "unresolved")
                or result.reference is None or (aligned and result.source_space != "native_t1")
                or set(folder.iterdir()) != set(expected.values())):
            raise ValueError("Incomplete or unresolved tractogram set")
        reference = load_image(result.reference, (3,))
        for name, path in expected.items():
            lines = nib.streamlines.TckFile.load(str(path)).streamlines
            check_tracks(lines, reference)
            if len(lines) != counts[name]:
                raise ValueError("Unexpected streamline count")

    files = {"reference": result.reference}
    files.update({f"transform_{i}": path for i, path in enumerate(result.transform_history)})
    metadata = dict(method=result.method, space=result.source_space, counts=counts,
                    evidence=result.frame_evidence)
    return Completion(branch.out, stage, key, files, validate, folder, metadata)


def export_record(branch, result, key):
    directory = branch.out / "dicom"

    def validate():
        counts = branch.status["aligned"]["streamlines"]
        tracks = {path: counts[name] for name, path in result.bundles.items()}
        if not tracks or set(counts) != set(result.bundles) or result.source_space != "native_t1":
            raise ValueError("Expected complete T1 bundles for export")
        _validate_study(directory, tracks, load_image(result.reference, (3,)).shape)

    return Completion(branch.out, "export", key, {}, validate, directory)
