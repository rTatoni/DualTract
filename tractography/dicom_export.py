# SPDX-License-Identifier: MPL-2.0
"""Private Karawun staging for T1-aligned results."""
import json
import shutil

import nibabel as nib
import numpy as np
import pydicom
from pydicom.errors import InvalidDicomError
from pydicom.uid import MRImageStorage, SurfaceSegmentationStorage

from .inputs import check_tracks, file_digest, load_image, metadata, read_header
from .records import BranchResult, PreparedExam


WRITTEN = "files written, unverified"


def check_template(template, series_uid, study_uid=None):
    if not template.is_file() or not template.stat().st_size:
        raise ValueError("DICOM export needs an existing matching T1 template")
    try:
        ds = read_header(template)
    except InvalidDicomError as exc:
        raise ValueError("Unreadable DICOM template") from exc
    if (ds.get("Modality") != "MR" or not ds.get("SeriesInstanceUID")
            or not ds.get("StudyInstanceUID") or not ds.get("SOPInstanceUID")
            or (series_uid and ds.SeriesInstanceUID != series_uid)
            or (study_uid and ds.StudyInstanceUID != study_uid)):
        raise ValueError("Template must belong to the selected T1 series")


def prepare_template(exam, shared, explicit):
    """Bind the template to the selected T1, without searching by filename or label."""
    series = exam.source_ids.get("t1")
    if not series:
        raise ValueError("Missing selected T1 series identity")
    study = None
    if series.startswith("sha256:"):
        if explicit is None:
            raise ValueError("NIfTI export requires --export-template")
        if series != "sha256:" + file_digest(exam.native_t1):
            raise ValueError("Native T1 changed after preparation")
        info = metadata(exam.native_t1)
        if not isinstance(info, dict) or not info.get("SeriesInstanceUID"):
            raise ValueError("NIfTI export requires SeriesInstanceUID in the native T1 JSON sidecar")
        series, study = info["SeriesInstanceUID"], info.get("StudyInstanceUID")
    else:
        root = shared.work / "conversion"
        manifest = root / "series.json"
        if explicit is None or manifest.exists():
            if not manifest.is_file():
                raise ValueError("Missing selected T1 series provenance")
            data = json.loads(manifest.read_text())
            study = data.get("study_uid")
            if not study or data.get("series", {}).get("t1", {}).get("series_uid") != series:
                raise ValueError("Inconsistent selected T1 series provenance")
        if explicit is None:
            # Conversion stages the selected instances in deterministic order.
            template = root / "dicom/t1/0.dcm"
            if template.resolve() != template:
                raise ValueError("Unexpected T1 template link")
            check_template(template, series, study)
            return template

    if not explicit.is_file():
        raise ValueError("Missing --export-template file")
    # Check and reuse the exact same private bytes for both routes.
    template = shared.work / "export_template.dcm"
    shutil.copyfile(explicit, template)
    check_template(template, series, study)
    return template


def _karawun_template(template, destination):
    """Karawun emits unsigned 16-bit samples but inherits the input signedness."""
    header = pydicom.dcmread(template, stop_before_pixels=True)
    header.PixelRepresentation = 0
    header.BitsAllocated = header.BitsStored = 16
    header.HighBit = 15
    for key in ("SmallestImagePixelValue", "LargestImagePixelValue"):
        if key in header:
            del header[key]
    header.save_as(destination)
    return destination


def write_dicom(run, template, t1, aligned, *, validate):
    """Run in the method workspace and publish only after output validation."""
    destination = run.work / "dicom_pending"
    destination.mkdir()
    run.command("importTractography", "--dicom-template", template, "--nifti", t1,
                "--tract-files", *aligned, "--output-dir", destination)
    validate(destination)
    destination.rename(run.out / "dicom")
    run.record(export=WRITTEN)


def _validate_study(directory, tracks, shape):
    """Check Karawun's MR slices and one linked surface object per input TCK."""
    images = sorted((directory / "T1").glob("*.dcm"))
    surfaces = {directory / path.stem / "FT_00.dcm": count for path, count in tracks.items()}
    expected = set(images) | surfaces.keys()
    if not images:
        raise RuntimeError("Exporter produced no readable DICOM reference images")
    for path in directory.rglob("*"):
        if path.is_symlink() or (not path.is_dir() and path not in expected):
            raise RuntimeError("Unexpected DICOM export product")

    instances, frames = set(), set()

    def read(path, sop_class):
        if not path.is_file() or not path.stat().st_size:
            raise RuntimeError("Missing or empty DICOM export product")
        ds = pydicom.dcmread(path)
        if (ds.get("SOPClassUID") != sop_class or not ds.get("SOPInstanceUID")
                or not ds.get("StudyInstanceUID") or not ds.get("SeriesInstanceUID")
                or not ds.get("FrameOfReferenceUID") or ds.SOPInstanceUID in instances):
            raise RuntimeError("Invalid or duplicate DICOM export instance")
        instances.add(ds.SOPInstanceUID)
        frames.add((ds.StudyInstanceUID, ds.FrameOfReferenceUID))
        if len(frames) != 1:
            raise RuntimeError("Inconsistent DICOM study or frame")
        return ds

    series = set()
    for path in images:
        ds = read(path, MRImageStorage)
        series.add(ds.SeriesInstanceUID)
        if (len(series) != 1 or ds.get("Modality") != "MR"
                or ds.get("PixelRepresentation") != 0 or ds.get("BitsAllocated") != 16
                or ds.get("BitsStored") != 16 or ds.get("HighBit") != 15
                or len(ds.get("PixelData", b"")) != ds.Rows * ds.Columns * 2
                or sorted((ds.Rows, ds.Columns, len(images))) != sorted(shape)):
            raise RuntimeError("Incomplete DICOM reference volume")
    reference = ds.SeriesInstanceUID
    slices = instances.copy()
    for path, count in surfaces.items():
        ds = read(path, SurfaceSegmentationStorage)
        refs = ds.get("ReferencedSeriesSequence", [])
        if (ds.SeriesInstanceUID in series or not ds.get("SurfaceSequence")
                or ds.get("NumberOfSurfaces") != len(ds.SurfaceSequence)
                or len(refs) != 1 or refs[0].get("SeriesInstanceUID") != reference
                or {item.get("ReferencedSOPInstanceUID")
                    for item in refs[0].get("ReferencedInstanceSequence", [])} != slices):
            raise RuntimeError("Incomplete or mismatched DICOM tract references")
        series.add(ds.SeriesInstanceUID)
        # Karawun splits large bundles into multiple surface chunks.
        lines = 0
        for surface in ds.SurfaceSequence:
            points = surface.SurfacePointsSequence[0]
            chunk = surface.SurfaceMeshPrimitivesSequence[0].LineSequence
            size = points.NumberOfSurfacePoints
            if (not chunk or not size or len(points.PointCoordinatesData) != 12 * size
                    or not np.isfinite(np.frombuffer(points.PointCoordinatesData, "<f4")).all()):
                raise RuntimeError("Empty or incomplete DICOM surface")
            for line in chunk:
                indices = np.frombuffer(line.get("PrimitivePointIndexList", b""), "<u2")
                if len(indices) < 2 or indices.min() < 1 or indices.max() > size:
                    raise RuntimeError("Invalid DICOM streamline indices")
            lines += len(chunk)
        if lines != count:
            raise RuntimeError("DICOM export changed the streamline count")


def export_branch(exam: PreparedExam, branch, result: BranchResult, template):
    """Only export the complete, published T1 result for this method."""
    record = branch.status.get("aligned", {})
    if (branch.status.get("alignment") != "complete" or result.method != branch.out.name
            or result.source_space != "native_t1" or result.reference != exam.native_t1
            or not result.bundles or set(result.bundles) != set(record.get("bundles", {}))):
        raise ValueError("Export requires complete native T1 alignment for this method")

    # Karawun derives the series name from the input basename. Use a neutral
    # name and ensure these are the exact T1 bytes used for alignment.
    staging = branch.work / "export"
    staging.mkdir()
    t1 = staging / ("T1.nii.gz" if exam.native_t1.name.endswith(".gz") else "T1.nii")
    shutil.copyfile(exam.native_t1, t1)
    if file_digest(t1) != record["reference"]["sha256"]:
        raise ValueError("Native T1 changed after alignment")
    target = load_image(t1, (3,))
    tracks = {}
    for name, path in result.bundles.items():
        if (path != branch.out / "aligned" / f"{name}_T1.tck" or path.resolve() != path
                or path != branch.out.parent / record["bundles"][name]):
            raise ValueError("Unexpected aligned bundle for DICOM export")
        lines = nib.streamlines.TckFile.load(str(path)).streamlines
        check_tracks(lines, target)
        if len(lines) != record["streamlines"][name]:
            raise ValueError("Aligned streamline count changed before export")
        tracks[path] = len(lines)

    header = _karawun_template(template, staging / "template.dcm")
    write_dicom(branch, header, t1, tracks,
                validate=lambda directory: _validate_study(directory, tracks, target.shape))
