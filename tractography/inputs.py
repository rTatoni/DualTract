# SPDX-License-Identifier: MPL-2.0
"""Study selection and image checks. Never write into source directories."""
import hashlib
import json
import re
from dataclasses import dataclass
from pathlib import Path

import nibabel as nib
import numpy as np
import pydicom
from pydicom.errors import InvalidDicomError

from .protocol import KUL_ANATOMY, SHARED_ROLES, Protocol, SeriesRule
from .records import SelectedSeries, SeriesSelection


@dataclass
class Inputs:
    dwi: Path
    t1: Path
    bval: Path
    bvec: Path
    reverse: Path | None = None


def file_digest(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def sidecar(image, suffix):
    return image.with_name(re.sub(r"\.nii(?:\.gz)?$", "", image.name) + suffix)


def metadata(image):
    path = sidecar(image, ".json")
    return json.loads(path.read_text()) if path.exists() else {}


def load_image(path, dimensions):
    if not path.name.endswith((".nii", ".nii.gz")):
        raise ValueError(f"Expected .nii or .nii.gz: {path.name}")
    img = nib.load(path)
    if img.ndim not in dimensions or min(img.shape) < 1:
        raise ValueError(f"Unexpected image dimensions for {path.name}: {img.shape}")
    if not np.isfinite(img.affine).all() or abs(np.linalg.det(img.affine[:3, :3])) < 1e-8:
        raise ValueError(f"Invalid spatial affine: {path.name}")
    if not (img.header["sform_code"] or img.header["qform_code"]):
        raise ValueError(f"Missing spatial reference: {path.name}")
    if img.header.get_xyzt_units()[0] not in ("mm", "unknown"):
        raise ValueError("Spatial units must be millimetres")
    return img


def load_structural(path, role):
    image = load_image(path, (3,))
    values = np.asarray(image.dataobj)
    if not np.isfinite(values).all() or np.ptp(values) == 0:
        raise ValueError(f"Invalid or constant {role} image")
    return image


def same_grid(img, reference):
    if img.shape[:3] != reference.shape[:3] or not np.allclose(
        img.affine, reference.affine, rtol=0, atol=1e-3
    ):
        raise ValueError("Image grid or orientation mismatch")


def check_tracks(streamlines, reference):
    if not len(streamlines) or min(map(len, streamlines)) < 2:
        raise ValueError("Empty or degenerate tractogram")
    # Keep temporary coordinate arrays small even for large bundles.
    inv = np.linalg.inv(reference.affine)
    for line in streamlines:
        xyz = nib.affines.apply_affine(inv, line)
        if (not np.isfinite(xyz).all() or (xyz < -0.5).any()
                or (xyz > np.array(reference.shape[:3]) - 0.5).any()):
            raise ValueError("Streamline outside image field of view or non-finite")


def gradients(img, bval, bvec, *, b0_max, allow_b0_only=False):
    count = img.shape[3] if img.ndim == 4 else 1
    vals = np.loadtxt(bval, ndmin=1)
    if vals.shape != (count,):
        raise ValueError("Expected one b-value and one FSL b-vector per DWI volume (3 x N)")
    if not np.isfinite(vals).all() or (vals < 0).any():
        raise ValueError("Invalid gradient values")
    b0 = vals <= b0_max
    if allow_b0_only and not b0.any():
        raise ValueError("No reverse b0 reference")
    if not allow_b0_only and (not b0.any() or b0.all()):
        raise ValueError("Need both b0 and diffusion-weighted volumes")
    if allow_b0_only and b0.all() and bvec is None:
        return np.flatnonzero(b0)
    if bvec is None:
        raise ValueError("Diffusion-weighted volumes require b-vectors")
    vecs = np.loadtxt(bvec, ndmin=2)
    if vecs.shape != (3, count):
        raise ValueError("Expected one b-value and one FSL b-vector per DWI volume (3 x N)")
    if not np.isfinite(vecs).all():
        raise ValueError("Invalid gradient values")
    if not np.allclose(np.linalg.norm(vecs[:, ~b0], axis=0), 1, atol=0.05):
        raise ValueError("Non-unit diffusion directions")
    return np.flatnonzero(b0)


def mean_reference(img, indices, destination):
    # Read individual volumes, never the entire diffusion acquisition.
    mean = np.zeros(img.shape[:3], dtype=np.float64)
    for i in indices:
        mean += np.asarray(img.dataobj[..., int(i)] if img.ndim == 4 else img.dataobj)
    mean /= len(indices)
    if not np.isfinite(mean).all() or np.ptp(mean) == 0:
        raise ValueError("Invalid or constant reference image")
    result = nib.Nifti1Image(mean.astype(np.float32), img.affine)
    result.header.set_xyzt_units("mm")
    nib.save(result, destination)


def read_header(path):
    return pydicom.dcmread(path, stop_before_pixels=True, specific_tags=[
        "StudyInstanceUID", "SeriesInstanceUID", "SeriesDescription",
        "ProtocolName", "SeriesNumber", "Modality", "ImageType", "SOPInstanceUID",
    ])


def _labels(ds):
    return tuple(" ".join((ds.get(tag) or "").casefold().split())
                 for tag in ("SeriesDescription", "ProtocolName"))


def _excluded(ds):
    image_type = ds.get("ImageType") or ()
    if isinstance(image_type, str):
        image_type = image_type.split("\\")
    if any(str(value).strip().upper() in {"DERIVED", "ADC", "TRACE", "FA"}
           for value in image_type):
        return True
    name = " ".join(_labels(ds)).replace("_", " ")
    return bool(re.search(r"adc|trace|locali[sz]er|scout|derived|isotropic|\bfa\b", name))


def inventory(root):
    if not root.is_dir():
        raise ValueError("Expected a single DICOM study directory")
    groups = {}
    studies = set()
    instances = set()
    excluded = set()
    for path in sorted(root.rglob("*")):
        if not path.is_file() or path.is_symlink():
            continue
        try:
            ds = read_header(path)
        except InvalidDicomError:
            continue
        if ds.get("Modality") != "MR":
            continue
        if not all(ds.get(tag) for tag in ("StudyInstanceUID", "SeriesInstanceUID", "SOPInstanceUID")):
            raise ValueError("MR instance missing study, series or instance UID")
        studies.add(ds.StudyInstanceUID)
        if ds.SOPInstanceUID in instances:
            raise ValueError("Repeated MR instance UID")
        instances.add(ds.SOPInstanceUID)
        uid = str(ds.SeriesInstanceUID)
        first, paths = groups.setdefault(uid, (ds, []))
        # A series must be safe in its entirety, regardless of traversal order.
        if _excluded(ds) or _labels(ds) != _labels(first):
            excluded.add(uid)
        paths.append(path)
    if len(studies) != 1:
        raise ValueError("Expected exactly one study with readable MR DICOM headers")
    return {uid: groups[uid] for uid in sorted(groups) if uid not in excluded}


def _matches(ds, role, rule):
    description, protocol_name = _labels(ds)
    if rule.description or rule.protocol_name:
        return all(not expected or " ".join(expected.casefold().split()) == actual
                   for expected, actual in ((rule.description, description),
                                            (rule.protocol_name, protocol_name)))

    name = f"{description} {protocol_name}".replace("_", " ")
    if role in ("dwi", "reverse"):
        diffusion = re.search(r"dwi|dti|diffusion|\bdiff\b", name)
        # AP and PA are acquisition labels only. Correction must verify metadata.
        reverse = re.search(r"\b(?:pa|rev|reverse|reversed)\b|p>>a", name)
        if role == "reverse":
            reference = diffusion or re.search(r"\bb0\b", name)
            return reference and reverse and not re.search(r"\bap\b|a>>p", name)
        return diffusion and not reverse
    if role == "flair":
        return "flair" in name
    if "flair" in name:
        return False
    if role == "t2":
        return "t2" in name
    if not re.search(r"t1|mprage|spgr", name):
        return False
    if role == "t1ce":
        return re.search(r"t1ce|\bce\b|\+c|post|gad|\bgd\b", name)
    if role == "t1_pre":
        return re.search(r"pre|non[- ]?contrast|without contrast", name)
    return role == "t1"


def select(groups, role, override=None, *, rule=SeriesRule()):
    if role not in SHARED_ROLES + KUL_ANATOMY:
        raise ValueError("Unknown series role")
    if override is not None:
        if override not in groups or _excluded(groups[override][0]):
            raise ValueError(f"Unknown or ineligible UID for {role}")
        return override
    matches = [uid for uid, (ds, _) in groups.items()
               if not _excluded(ds) and _matches(ds, role, rule)]
    if len(matches) != 1:
        raise ValueError(f"Found {len(matches)} candidates for {role}. Review the rule or specify a UID")
    return matches[0]


def select_series(groups, protocol: Protocol, *, overrides=None) -> SeriesSelection:
    """Resolve shared roles independently of KUL and retain the acquired T1."""
    roles = protocol.dicom_roles()
    overrides = {k: v for k, v in (overrides or {}).items() if v is not None}
    if overrides.keys() - roles.keys():
        raise ValueError("UID override for an unrequested series role")
    if len(set(overrides.values())) != len(overrides):
        raise ValueError("Select distinct series for each role")
    studies = {ds.get("StudyInstanceUID") for ds, _ in groups.values()}
    if len(studies) != 1 or not all(studies):
        raise ValueError("Expected exactly one study with eligible MR series")
    selected = {}
    used = set()
    for role, rule in roles.items():
        override = overrides.get(role)
        candidates = groups
        if role == "dwi" and "reverse" in overrides and override is None:
            candidates = {uid: group for uid, group in groups.items() if uid != overrides["reverse"]}
        uid = select(candidates, role, override, rule=rule)
        if uid in used:
            raise ValueError("Select distinct series for each role")
        used.add(uid)
        matched_by = "override" if override else "protocol" if rule != SeriesRule() else "default"
        selected[role] = SelectedSeries(uid, tuple(sorted(groups[uid][1])), matched_by)
    return SeriesSelection(str(studies.pop()), selected)


def nifti_inputs(args):
    dwi = args.raw or args.preprocessed
    return Inputs(dwi, args.t1, args.bval or sidecar(dwi, ".bval"),
                  args.bvec or sidecar(dwi, ".bvec"), args.reverse)
