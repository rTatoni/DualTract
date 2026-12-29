# SPDX-License-Identifier: MPL-2.0
"""Plan unified prerequisites independently of the CLI and run directories."""
from dataclasses import dataclass
import hashlib
import os
from pathlib import Path
import re
import shutil
import subprocess

from .inputs import file_digest
from .protocol import METHODS, PREPROCESSING, Protocol
from .records import needs_bias


MSBP_IMAGE = "sebastientourbier/multiscalebrainparcellator:v1.1.1"
# The patched KUL_NIS script requests this local image by ID with --pull=never.
HD_GLIO_IMAGE = "sha256:ff04e0dec039962eccee01021cc4587bbc9458c49339288603fddb3f09a30624"
BIAS_TOOLS = ("dwibiascorrect", "N4BiasFieldCorrection")


@dataclass(frozen=True)
class Requirement:
    stage: str
    kind: str
    name: str
    path: str | None = None


@dataclass(frozen=True)
class Inventory:
    source: str
    method: str
    preprocessing: str
    cores: int
    requirements: tuple[Requirement, ...]


@dataclass(frozen=True)
class Finding:
    requirement: Requirement
    available: bool
    version: str | None = None
    digest: str | None = None


@dataclass(frozen=True)
class Report:
    inventory: Inventory
    findings: tuple[Finding, ...]

    @property
    def ready(self) -> bool:
        return all(finding.available for finding in self.findings)

    @property
    def missing(self) -> dict[str, list[str]]:
        stages = {}
        for finding in self.findings:
            if not finding.available:
                item = finding.requirement
                stages.setdefault(item.stage, []).append(item.name)
        return stages


def inventory(protocol: Protocol, source: str, *, protocol_path: Path | None = None,
              alignment: bool = False, export_template: Path | None = None,
              export_dicom: bool = False, lesion_source: str | None = None,
              prior_treatments: tuple[str, ...] = ()) -> Inventory:
    """Plan a native run by default. Export also needs registration.

    KUL tract definitions come from the pinned catalogue and protocol
    overrides. The two-column file is a generated output, not an external input.
    Pass the selected lesion source once intake is known. A protocol with
    anatomical acquisitions defaults to HD-GLIO unless a reviewed mask is supplied.
    """
    if source not in ("dicom", "raw", "preprocessed"):
        raise ValueError(f"Unknown input: {source}")
    if lesion_source not in (None, "hdglio", "reviewed"):
        raise ValueError("Unknown lesion source")
    if (protocol.method not in METHODS or protocol.preprocessing not in PREPROCESSING
            or protocol.conversion_profile != "dcm2bids" or protocol.paired_acquisition != "required"):
        raise ValueError("Unsupported method or preprocessing profile")
    if type(protocol.cores) is not int or protocol.cores < 1:
        raise ValueError("Expected a positive core budget")

    items = []

    def tools(stage, *names):
        items.extend(Requirement(stage, "tool", name) for name in names)

    def file(stage, name, path):
        items.append(Requirement(stage, "file", name, str(path) if path is not None else None))

    def container(stage, image):
        tools(stage, "kul-container" if stage.startswith("kul.") and rootless_kul() else "docker")
        items.append(Requirement(stage, "image", image))

    if protocol_path is not None:
        file("shared", "protocol", protocol_path)
    if source == "dicom":
        tools("shared.conversion", protocol.conversion_profile, "dcm2niix")
        file("shared.conversion", "conversion.config", protocol.conversion_config)
    tools("shared", "mrconvert", "dwiextract", "mrmath")
    if source != "preprocessed":
        tools("shared.correction", "dwidenoise", "mrdegibbs", "mrcat", "dwifslpreproc",
              "topup", "eddy")
    prior = prior_treatments if source == "preprocessed" else ()
    if protocol.preprocessing == "extended":
        if "signal_drift" not in prior:
            tools("shared.extended", "hd-bet")
        if needs_bias(prior):
            tools("shared.extended", *BIAS_TOOLS)

    if protocol.method in ("tractseg", "both"):
        if protocol.tractseg_image:
            container("tractseg", protocol.tractseg_image)
        else:
            tools("tractseg", "TractSeg", "Tracking", "bet", "dwi2response", "dwi2fod", "sh2peaks")

    if protocol.method in ("kul", "both"):
        tools("kul.anatomy", "KUL_VBG.sh", "antsRegistration", "antsApplyTransforms")
        # VBG's template fill and -P 1 run locally even for reviewed masks.
        tools("kul.graft", "recon-all", "mri_convert", "mri_mask", "mri_annotation2label",
              "mri_aparc2aseg", "antsRegistrationSyN.sh", "antsBrainExtraction.sh",
              "antsAtroposN4.sh", "DenoiseImage", "ImageMath", "fslmaths", "fslstats",
              "fslorient", "fslswapdim", "mrcalc", "mrstats", "mrhistmatch",
              "mrthreshold", "maskfilter", "labelconvert", "bc")
        if lesion_source != "reviewed":
            tools("kul.anatomy", "KUL_anat_biascorrect.sh", "KUL_anat_register.sh",
                  "KUL_anat_segment_tumor.sh", "N4BiasFieldCorrection")
            if lesion_source == "hdglio" or protocol.kul_anatomy:
                tools("kul.segmentation", "resseg", "resseg-mni", "run_fastsurfer.sh",
                      "mrgrid", "maskfilter", "mrcalc", "mrstats", "mrinfo")
                container("kul.segmentation", HD_GLIO_IMAGE)
        container("kul.parcellation", MSBP_IMAGE)
        items.append(Requirement("kul.parcellation", "licence", "FreeSurfer"))
        if protocol.preprocessing == "historical" and needs_bias(prior):
            tools("kul.model", *BIAS_TOOLS)
        tools("kul.model", "mrinfo", "dwi2mask", "dwi2response", "dwi2fod", "dwi2tensor")
        tools("kul.regions", "mri_cc", "mrgrid", "mrfilter", "tensor2metric", "warpinit",
              "warpcorrect", "antsIntermodalityIntrasubject.sh", "WarpTimeSeriesImageMultiTransform")
        tools("kul.tracking", "KUL_FWT_make_VOIs.sh", "KUL_FWT_make_TCKs.sh", "tckgen",
              "kul-fbc", "tckstats", "tckmap", "tcktransform", "fod2fixel", "fixel2voxel",
              "scil_tractogram_filter_by_roi", "scil_tractogram_detect_loops",
              "scil_bundle_reject_outliers", "scil_tractogram_smooth")

    exporting = export_dicom or export_template is not None
    if alignment or exporting:
        # The rigid wrapper uses PrintHeader to select its resolution schedule.
        tools("registration", "antsRegistrationSyN.sh", "antsRegistration", "PrintHeader",
              "ConvertTransformFile")
    if exporting:
        tools("export", "importTractography")
    if export_template is not None:
        file("export", "export_template", export_template)

    return Inventory(source, protocol.method, protocol.preprocessing, protocol.cores, tuple(items))


# Only query known version flags. In particular, never execute a KUL driver,
# a model entry point or a container to guess its version.
MRTRIX = {
    "mrconvert", "mrinfo", "dwiextract", "mrmath", "dwidenoise", "mrdegibbs", "mrcat",
    "dwifslpreproc", "dwibiascorrect", "dwi2mask", "dwi2response", "dwi2fod",
    "dwi2tensor", "tckgen", "transformconvert", "transformcalc", "warpinit",
    "transformcompose", "tcktransform",
}


def rootless_kul():
    return os.environ.get("DUALTRACT_KUL_BACKEND") == "rootless"


def freesurfer_licence() -> Path | None:
    """Resolve the same readable licence for preflight and MSBP, using metadata only."""
    path = os.environ.get("FS_LICENSE")
    home = os.environ.get("FREESURFER_HOME")
    if not path and home:
        path = Path(home) / "license.txt"
    if path:
        try:
            target = Path(path).resolve(strict=True)
            if target.is_file() and target.stat().st_size and os.access(target, os.R_OK):
                return target
        except (OSError, RuntimeError):
            pass
    return None


def _local_version(name, executable):
    """Identify scripts without invoking them, including the managed model assets."""
    if not executable or not Path(executable).is_file():
        return None
    files = [Path(executable)]
    packages = {"TractSeg": ("models", "tractseg"), "hd-bet": ("models", "hd_bet"),
                "importTractography": ("export", "karawun")}
    if name in packages:
        if not os.environ.get("DUALTRACT_ROOT"):
            return None
        root = Path(os.environ["DUALTRACT_ROOT"])
        if not files[0].resolve().is_relative_to(root.resolve()):
            return None
        env, package = packages[name]
        lib = root / "envs" / env / "lib"
        records = list(lib.glob(f"python3.*/site-packages/{package}-*.dist-info/RECORD"))
        if len({p.resolve() for p in records}) != 1:
            return None
        files.append(records[0])
        if name == "TractSeg":
            folder = Path(os.environ.get("TRACTSEG_WEIGHTS_DIR", root / "weights"))
            weights = sorted(folder.glob("pretrained_weights_*.npz"))
            if len(weights) != 6:
                return None
            files.extend(weights)
        elif name == "hd-bet":
            folder = root / "hd-bet_params/release_2.0.0"
            files.extend([folder / "fold_all/checkpoint_final.pth", folder / "plans.json",
                          folder / "dataset.json"])
    hashes = "".join(file_digest(path) for path in files)
    return "sha256:" + hashlib.sha256(hashes.encode()).hexdigest()


class Probes:
    """Read-only local checks. A failed version lookup does not imply a missing tool."""

    def _executable(self, name):
        if name == "run_fastsurfer.sh":
            home = os.environ.get("FASTSURFER_HOME")
            return home and shutil.which(str(Path(home) / name))
        candidates = ("eddy", "eddy_cpu", "eddy_openmp", "eddy_cuda") if name == "eddy" else (name,)
        return next((path for candidate in candidates if (path := shutil.which(candidate))), None)

    def tool(self, name):
        return bool(self._executable(name))

    def file(self, path):
        target = Path(path)
        return target.is_file() and target.stat().st_size > 0 and os.access(target, os.R_OK)

    def licence(self):
        return freesurfer_licence() is not None

    def _query(self, *args):
        result = subprocess.run(list(args), check=True, timeout=5, stdin=subprocess.DEVNULL,
                                stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                text=True, errors="replace")
        return result.stdout.strip()

    def version(self, name):
        if name in MRTRIX:
            flag = "-version"
        elif name in ("docker", "dcm2bids", "dcm2niix", "antsRegistration"):
            flag = "--version"
        else:
            return _local_version(name, self._executable(name))
        match = re.search(r"\b[vV]?(\d+\.\d+(?:\.\d+)*(?:[-+][\w.-]+)?)", self._query(name, flag))
        return match.group(1) if match else None

    def image(self, name):
        if rootless_kul() and name in (MSBP_IMAGE, HD_GLIO_IMAGE):
            bundle = "hd-glio-auto" if name == HD_GLIO_IMAGE else "multiscalebrainparcellator"
            result = self._query("kul-container", bundle, "id")
            return result if re.fullmatch(r"sha256:[0-9a-f]{64}", result) else None
        # Inspect the local image only. Prefer a repository digest, falling back
        # to the content-addressed image ID for locally built images.
        output = self._query("docker", "image", "inspect", "--format",
                             "{{join .RepoDigests \",\"}} {{.Id}}", "--", name)
        match = re.search(r"\bsha256:[0-9a-f]{64}\b", output)
        return match.group() if match else "unresolved"


def check(plan: Inventory, probes: Probes | None = None) -> Report:
    """Collect all stage failures without creating a run or executing a workflow."""
    if probes is None:
        probes = Probes()
    cache = {}

    def probe(kind, *args):
        key = (kind, *args)
        if key not in cache:
            try:
                cache[key] = getattr(probes, kind)(*args)
            except (OSError, subprocess.SubprocessError):
                cache[key] = None
        return cache[key]

    findings = []
    for item in plan.requirements:
        version = digest = None
        if item.kind == "tool":
            available = probe("tool", item.name)
            if available:
                version = probe("version", item.name) or "unresolved"
        elif item.kind == "image":
            if probe("tool", "kul-container" if item.stage.startswith("kul.") and rootless_kul() else "docker"):
                digest = probe("image", item.name)
            available = bool(digest)
        elif item.kind == "licence":
            available = probe("licence")
        elif item.kind == "file":
            available = item.path is not None and probe("file", item.path)
        else:
            raise ValueError(f"Unknown prerequisite kind: {item.kind}")
        findings.append(Finding(item, bool(available), version, digest))
    return Report(plan, tuple(findings))
