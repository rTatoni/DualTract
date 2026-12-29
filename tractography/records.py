# SPDX-License-Identifier: MPL-2.0
"""Immutable handoffs between shared preparation and individual methods."""
from dataclasses import dataclass, field
import json
import os
from pathlib import Path
from types import MappingProxyType
from typing import Mapping


DSI_BIAS = "DSI Studio b0 bias correction"
DSI_STEPS = ("FSL eddy", DSI_BIAS)


def needs_bias(corrections):
    return not {"dwibiascorrect", DSI_BIAS}.intersection(corrections)


def _private_manifest(path, data):
    with os.fdopen(os.open(path, os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o600), "w") as file:
        json.dump(data, file, indent=2)
    return path


@dataclass(frozen=True)
class SelectedSeries:
    uid: str = field(repr=False)
    files: tuple[Path, ...] = field(repr=False)
    matched_by: str


@dataclass(frozen=True)
class SeriesSelection:
    """Private inputs for conversion. Never include these identifiers in run status."""

    study_uid: str = field(repr=False)
    series: Mapping[str, SelectedSeries]

    def __post_init__(self):
        object.__setattr__(self, "series", MappingProxyType(dict(self.series)))

    @property
    def t1_uid(self):
        return self.series["t1"].uid

    @property
    def source_ids(self):
        return {role: item.uid for role, item in self.series.items()}

    def write_provenance(self, private_dir: Path):
        """Create a new owner-only manifest in the private shared workspace."""
        path = private_dir / "series.json"
        data = {
            "study_uid": self.study_uid,
            "series": {role: {"series_uid": item.uid, "matched_by": item.matched_by,
                              "instances": len(item.files)}
                       for role, item in self.series.items()},
        }
        return _private_manifest(path, data)


@dataclass(frozen=True)
class ConvertedExam:
    """Uncorrected images and private source UIDs or NIfTI hashes by role."""

    images: Mapping[str, Path]
    source_ids: Mapping[str, str] = field(repr=False)
    bval: Path
    bvec: Path

    def __post_init__(self):
        if self.images.keys() != self.source_ids.keys():
            raise ValueError("Each converted image needs a source")
        object.__setattr__(self, "images", MappingProxyType(dict(self.images)))
        object.__setattr__(self, "source_ids", MappingProxyType(dict(self.source_ids)))

    def write_provenance(self, bids: Path):
        mapping = {role: {"series_uid": self.source_ids[role],
                          "image": str(path.relative_to(bids))}
                   for role, path in self.images.items()}
        mapping["dwi"].update(bval=str(self.bval.relative_to(bids)),
                              bvec=str(self.bvec.relative_to(bids)))
        return _private_manifest(bids.parent / "converted.json", mapping)


@dataclass(frozen=True)
class PreparedExam:
    """The two corrected DWI representations share gradients and a b0 reference."""

    corrected_mif: Path
    corrected_nifti: Path
    bval: Path
    bvec: Path
    mean_b0: Path
    native_t1: Path
    source_ids: Mapping[str, str] = field(repr=False)
    corrections: tuple[str, ...]
    kul_anatomy: Mapping[str, Path] = field(default_factory=dict, repr=False)
    reviewed_mask: "ReviewedMask | None" = field(default=None, repr=False)

    def __post_init__(self):
        # Snapshot mutable inputs so later changes cannot alter either branch's provenance.
        object.__setattr__(self, "source_ids", MappingProxyType(dict(self.source_ids)))
        object.__setattr__(self, "corrections", tuple(self.corrections))
        object.__setattr__(self, "kul_anatomy", MappingProxyType(dict(self.kul_anatomy)))

    @property
    def needs_kul_bias(self):
        """Only untreated shared diffusion data need a KUL-specific bias step."""
        return needs_bias(self.corrections)


@dataclass(frozen=True)
class ReviewedMask:
    """Review bound to the native target and the exact private mask copy."""

    frame: str
    coverage: str
    t1_sha256: str
    mask_sha256: str


@dataclass(frozen=True)
class KulAnatomy:
    """The segmentation reference can be a separately acquired pre-contrast T1."""

    native_t1: Path
    reference: Path
    mask: Path
    frame: str
    coverage: str
    source: str


@dataclass(frozen=True)
class KulGraft:
    """VBG products and the separate BIDS input for parcellation."""

    participant: str
    session: str | None
    frame: str
    filled_t1: Path
    aparc_aseg: Path
    bids: Path
    staged_t1: Path


@dataclass(frozen=True)
class KulParcellation:
    """Keep both derivative trees intact for FWT's neighbouring-file lookups."""

    cmp: Path
    freesurfer: Path
    scale3: Path
    aparc_aseg: Path


@dataclass(frozen=True)
class KulModel:
    """Native diffusion products. Only the four FWT inputs share a directory."""

    dwi: Path
    mask: Path
    wmfod: Path
    tensor: Path
    csffod: Path
    gmfod: Path | None

    @property
    def fwt_dir(self):
        return self.dwi.parent


@dataclass(frozen=True)
class KulRegions:
    """Private inputs and VOI output reused by the matching FWT tracking run."""

    participant: str
    session: str | None
    targets: tuple[str, ...]
    config: Path
    dwi_dir: Path
    scale3: Path
    aparc_aseg: Path
    output: Path
    rois: Path
    fa: Path


@dataclass(frozen=True)
class VerifiedPointMap:
    """Adapter-verified forward RAS+ mm affine from a named frame to native T1.

    The adapter supplies the verification evidence and digest of the reviewed
    matrix. A transform history alone never authorizes a new application.
    """

    source_space: str
    reference: Path
    native_t1: Path
    path: Path
    sha256: str
    evidence: str


@dataclass(frozen=True)
class BranchResult:
    """One method's named tractograms. None denotes an unverified space or reference."""

    method: str
    bundles: Mapping[str, Path]
    source_space: str | None
    reference: Path | None
    transform_history: tuple[Path, ...] = ()
    frame_evidence: tuple[str, ...] = ()
    to_native_t1: VerifiedPointMap | None = None

    def __post_init__(self):
        if self.method not in ("kul", "tractseg"):
            raise ValueError("A branch result must belong to one method")
        object.__setattr__(self, "bundles", MappingProxyType(dict(self.bundles)))
        object.__setattr__(self, "transform_history", tuple(self.transform_history))
        object.__setattr__(self, "frame_evidence", tuple(self.frame_evidence))
