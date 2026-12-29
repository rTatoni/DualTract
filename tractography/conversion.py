# SPDX-License-Identifier: MPL-2.0
"""Private, single-exam DICOM intake shared by both preprocessing profiles."""
from dataclasses import dataclass
import json
from pathlib import Path
import shutil

from .inputs import inventory, read_header, select_series, sidecar
from .protocol import PREPROCESSING, Protocol
from .records import ConvertedExam, SeriesSelection


# A reverse acquisition may be a b0 reference or a full diffusion series.
_TARGETS = {
    "dwi": {("dwi", "dwi")},
    "reverse": {("fmap", "epi"), ("dwi", "dwi")},
    "t1": {("anat", "T1w")},
    "t1_pre": {("anat", "T1w")},
    "t1ce": {("anat", "T1w")},
    "t2": {("anat", "T2w")},
    "flair": {("anat", "FLAIR")},
}


@dataclass(frozen=True)
class ConversionWorkspace:
    dicom: Path
    config: Path
    bids: Path


def _unique_keys(pairs):
    result = dict(pairs)
    if len(result) != len(pairs):
        raise ValueError("Duplicate JSON key in conversion data")
    return result


def _reviewed_rules(path):
    """Accept only literal dcm2bids 3.3.1 descriptions, never commands or overrides."""
    if path is None or not path.is_file():
        raise ValueError("DICOM intake requires a reviewed conversion.config")
    config = json.loads(path.read_text(encoding="utf-8"), object_pairs_hook=_unique_keys)
    if (not isinstance(config, dict) or set(config) != {"descriptions"}
            or not isinstance(config["descriptions"], list)):
        raise ValueError("Expected a dcm2bids descriptions list only")
    rules = {}
    for rule in config["descriptions"]:
        if not isinstance(rule, dict) or set(rule) != {"id", "datatype", "suffix", "criteria"}:
            raise ValueError("Expected id, datatype, suffix and criteria for each description")
        role = rule["id"]
        if not all(isinstance(rule[k], str) for k in ("id", "datatype", "suffix")):
            raise ValueError("Expected text for id, datatype and suffix")
        if (rule["datatype"], rule["suffix"]) not in _TARGETS.get(role, ()):
            raise ValueError("Invalid conversion role or BIDS target")
        if role in rules:
            raise ValueError(f"Duplicate conversion rule for {role}")
        criteria = rule["criteria"]
        if (not isinstance(criteria, dict) or not criteria
                or criteria.keys() - {"SeriesDescription", "ProtocolName", "SeriesNumber"}):
            raise ValueError(f"Expected exact acquisition criteria for {role}")
        for key, value in criteria.items():
            if key == "SeriesNumber":
                if type(value) is not int:
                    raise ValueError(f"Expected integer SeriesNumber for {role}")
            elif (not isinstance(value, str) or not value.strip()
                  or any(char in value for char in "*?[]")):
                raise ValueError(f"Expected literal labels for {role}")
        rules[role] = rule
    return rules


def _matches(data, criteria):
    return all(data.get(key) == value for key, value in criteria.items())


def _stage_series(directory, series, study_uid, role):
    directory.mkdir()
    if not series.files:
        raise ValueError(f"No selected instances for {role}")
    keys = ("SeriesDescription", "ProtocolName", "SeriesNumber")
    first = None
    for i, source in enumerate(series.files):
        copy = directory / f"{i}.dcm"
        shutil.copyfile(source, copy)
        header = read_header(copy)
        if (header.get("SeriesInstanceUID") != series.uid
                or header.get("StudyInstanceUID") != study_uid):
            raise ValueError(f"Selected source changed for {role}")
        values = {key: header.get(key) for key in keys}
        if first is None:
            first = values
        elif first != values:
            raise ValueError(f"Inconsistent conversion metadata within {role}")
    return first


def prepare_conversion(work: Path, protocol: Protocol, selection: SeriesSelection):
    """Stage selected instances once under a fresh, owner-only shared directory."""
    if protocol.preprocessing not in PREPROCESSING or protocol.conversion_profile != "dcm2bids":
        raise ValueError("Expected unified dcm2bids conversion")
    if set(selection.series) != set(protocol.dicom_roles()):
        raise ValueError("Selection does not match requested conversion roles")
    rules = _reviewed_rules(protocol.conversion_config)
    if selection.series.keys() - rules.keys():
        raise ValueError("Missing reviewed rule for a selected series")

    root = work / "conversion"
    root.mkdir(mode=0o700)
    workspace = ConversionWorkspace(root / "dicom", root / "rules.json", root / "bids")
    workspace.dicom.mkdir()
    workspace.bids.mkdir()
    headers = {role: _stage_series(workspace.dicom / role, series, selection.study_uid, role)
               for role, series in selection.series.items()}

    descriptions = []
    for role, header in headers.items():
        rule = rules[role]
        criteria = rule["criteria"]
        # Anonymized sidecars need not contain UIDs. Narrow a reviewed rule to
        # its selected series number when present, then prove it is unique.
        if header.get("SeriesNumber") is not None:
            criteria.setdefault("SeriesNumber", int(header["SeriesNumber"]))
        if [r for r, ds in headers.items() if _matches(ds, criteria)] != [role]:
            raise ValueError(f"Conversion rule must uniquely match selected {role}")
        descriptions.append({**rule, "custom_entities": "acq-" + role.replace("_", "")})

    selection.write_provenance(root)
    workspace.config.write_text(json.dumps({"descriptions": descriptions}, indent=2))
    return workspace


def _require_file(path, role):
    if path.is_symlink() or not path.is_file() or not path.stat().st_size:
        raise ValueError(f"Missing or empty converted {role} {path.suffix}")
    return path


def _resolve_outputs(directory, prefix, rules, selection):
    """Match the actual BIDS files, allowing additional automatic entities."""
    images = {}
    for rule in rules:
        role = rule["id"]
        folder = directory / rule["datatype"]
        candidates = []
        for image in folder.glob("*.nii*"):
            if not image.name.endswith((".nii", ".nii.gz")):
                continue
            stem = sidecar(image, "").name
            entities = stem.split("_")
            if (stem.startswith(prefix + "_") and rule["custom_entities"] in entities
                    and entities[-1] == rule["suffix"]):
                candidates.append(image)
        if len(candidates) != 1:
            raise ValueError(f"Expected one converted {role} image, got {len(candidates)}")
        image = _require_file(candidates[0], role)
        path = _require_file(sidecar(image, ".json"), role)
        data = json.loads(path.read_text(encoding="utf-8"), object_pairs_hook=_unique_keys)
        uid = selection.series[role].uid
        if (not isinstance(data, dict) or not _matches(data, rule["criteria"])
                or data.get("SeriesInstanceUID", uid) != uid
                or data.get("StudyInstanceUID", selection.study_uid) != selection.study_uid):
            raise ValueError(f"Converted sidecar disagrees with selected {role}")
        if rule["datatype"] == "dwi":
            for suffix in (".bval", ".bvec"):
                _require_file(sidecar(image, suffix), role)
        images[role] = image

    return ConvertedExam(images, selection.source_ids, sidecar(images["dwi"], ".bval"),
                         sidecar(images["dwi"], ".bvec"))


def select_dicom(args) -> SeriesSelection:
    return select_series(inventory(args.dicom), args.protocol, overrides={
        "dwi": args.dwi_uid, "reverse": args.reverse_uid, "t1": args.t1_uid,
    })


def conversion_record(args, selection, shared, report, directory):
    # Local imports keep conversion usable independently of the unified runner.
    from .completion import Completion
    from .fingerprints import fingerprint

    root = shared.work / "conversion"
    rules = _reviewed_rules(args.protocol.conversion_config)
    active = {role: rules[role] for role in selection.series}
    instances = {f"{role}/{i}": path for role, series in selection.series.items()
                 for i, path in enumerate(series.files)}
    key = fingerprint("conversion", scope="shared", sources=instances, upstream={},
                      settings={"rules": active, "series": selection.source_ids,
                                "study": selection.study_uid}, report=report)
    files = {name: root / name for name in
             ("rules.json", "series.json", "converted.json", "dicom/t1/0.dcm")}
    return Completion(shared.out, "conversion", key, files, lambda: None, tree=directory)


def convert_dicom(args, shared, *, selection=None, report=None, resume=False) -> ConvertedExam | None:
    """Verify selected BIDS products before deciding whether to convert."""
    if args.dicom is None:
        return None
    if shared.work.resolve().is_relative_to(args.dicom.resolve()):
        raise ValueError("Write conversion outputs outside the DICOM directory")
    if selection is None:
        selection = select_dicom(args)
    subject = args.subject or "exam"
    root = shared.work / "conversion"
    directory = root / "bids" / f"sub-{subject}"
    prefix = directory.name
    if args.session:
        directory /= f"ses-{args.session}"
        prefix += "_" + directory.name

    record = None
    if report is not None:
        record = conversion_record(args, selection, shared, report, directory)
    if resume:
        if record and record.verified():
            rules = json.loads((root / "rules.json").read_text())["descriptions"]
            return _resolve_outputs(directory, prefix, rules, selection)
        shared.retire("conversion.complete.json", "work/conversion")

    workspace = prepare_conversion(shared.work, args.protocol, selection)
    rules = json.loads(workspace.config.read_text())["descriptions"]
    command = ["dcm2bids", "-d", workspace.dicom, "-p", subject]
    if args.session:
        command.extend(["-s", args.session])
    shared.command(*command, "-c", workspace.config, "-o", workspace.bids,
                   "--auto_extract_entities")
    result = _resolve_outputs(directory, prefix, rules, selection)
    result.write_provenance(workspace.bids)
    if record:
        record.commit()
    return result
