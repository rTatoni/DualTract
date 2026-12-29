# SPDX-License-Identifier: MPL-2.0
"""Version 1 research protocols. Loading a protocol never opens imaging inputs."""
from dataclasses import dataclass, field
from pathlib import Path
import re

import yaml

from .kul_bundles import BUNDLE_PAIRS, KUL_BUNDLES


METHODS = ("kul", "tractseg", "both")
PREPROCESSING = ("historical", "extended")
SHARED_ROLES = ("t1", "dwi", "reverse")
KUL_ANATOMY = ("t1_pre", "t1ce", "t2", "flair")
KUL_TISSUES = {"wm_gm_csf": ("wm", "gm", "csf"), "wm_csf": ("wm", "csf")}


def validate_bundles(bundles):
    """Only explicit individual names can be used as output filenames."""
    if (not bundles or isinstance(bundles, str)
            or any(not isinstance(b, str) or not re.fullmatch(r"[a-zA-Z0-9][a-zA-Z0-9_+-]*", b)
                   or b == "all" for b in bundles)
            or len(set(bundles)) != len(bundles)):
        raise ValueError("Specify unique individual bundle names")


@dataclass(frozen=True)
class SeriesRule:
    """All supplied DICOM labels must match. An empty rule uses role defaults."""

    description: str | None = None
    protocol_name: str | None = None


@dataclass(frozen=True)
class Protocol:
    version: int = 1
    method: str = "tractseg"
    cores: int = 1
    preprocessing: str = "historical"
    conversion_profile: str = "dcm2bids"
    conversion_config: Path | None = None
    paired_acquisition: str = "required"
    tractseg_fibers: int = 5000
    tractseg_image: str | None = None
    bundle_pairs: dict[str, str] = field(default_factory=dict)
    kul_counts: dict[str, int] = field(default_factory=dict)
    kul_tracking_mode: int = 1
    series: dict[str, SeriesRule] = field(default_factory=dict)
    kul_anatomy: dict[str, SeriesRule] = field(default_factory=dict)
    kul_tissue_model: str = "wm_gm_csf"
    hd_bet_device: str = "cuda"
    kul_graft_mask: str = "vbg"

    def dicom_roles(self) -> dict[str, SeriesRule]:
        if self.series.keys() - set(SHARED_ROLES) or self.kul_anatomy.keys() - set(KUL_ANATOMY):
            raise ValueError("Invalid shared or KUL anatomy role")
        roles = {role: self.series.get(role, SeriesRule()) for role in SHARED_ROLES}
        if self.method in ("kul", "both"):
            roles.update(self.kul_anatomy)
        return roles

    def kul_targets(self, bundles):
        """Resolve each output name to one distinct FWT target, preserving order."""
        validate_bundles(bundles)
        targets = {}
        for bundle in bundles:
            if self.method == "kul" and bundle in KUL_BUNDLES:
                name = bundle
            elif bundle in BUNDLE_PAIRS:
                name = BUNDLE_PAIRS[bundle]
            elif self.method == "both":
                raise ValueError(f"No paired TractSeg name for {bundle}. Use a paired name or run KUL separately.")
            else:
                raise ValueError(f"Unknown KUL bundle {bundle}. See tractography/kul_bundles.py")
            if self.bundle_pairs.get(bundle, name) != name:
                raise ValueError(f"Unsupported KUL mapping for {bundle}")
            if name in targets:
                raise ValueError(f"Duplicate KUL target {name}")
            count = self.kul_counts.get(name, KUL_BUNDLES[name].count)
            targets[name] = _positive(count, f"kul.counts.{name}")
        return targets


class _ProtocolLoader(yaml.SafeLoader):
    def construct_mapping(self, node, deep=False):
        mapping = super().construct_mapping(node, deep=deep)
        if len(mapping) != len(node.value):
            raise ValueError("Duplicate protocol key")
        return mapping


def _section(value, name, keys):
    if not isinstance(value, dict):
        raise ValueError(f"{name} must be a mapping")
    for key in value:
        if key not in keys:
            raise ValueError(f"Unknown {name} key: {key}")
    return value


def _positive(value, name):
    if type(value) is not int or value < 1:
        raise ValueError(f"{name} must be a positive integer")
    return value


def _choice(value, name, choices):
    if value not in choices:
        raise ValueError(f"{name} must be one of {choices}")
    return value


def _string(value, name):
    if not isinstance(value, str) or not value.strip() or "\0" in value:
        raise ValueError(f"{name} must be a non-empty string")
    return value


def _series_rules(value, section, roles):
    rules = {}
    for role, settings in _section(value, section, roles).items():
        name = f"{section}.{role}"
        fields = _section(settings, name, ("description", "protocol_name"))
        rules[role] = SeriesRule(**{k: _string(v, f"{name}.{k}") for k, v in fields.items()})
    return rules


def load_protocol(path: Path) -> Protocol:
    try:
        with path.open(encoding="utf-8") as stream:
            data = yaml.load(stream, Loader=_ProtocolLoader)
    except (OSError, yaml.YAMLError) as exc:
        raise ValueError(f"Cannot read protocol: {exc}") from exc

    _section(data, "protocol", ("version", "method", "cores", "preprocessing",
                                "conversion", "paired_acquisition", "tractseg",
                                "bundle_pairs", "kul", "series", "hd_bet_device"))
    if type(data.get("version")) is not int or data["version"] != 1:
        raise ValueError("Expected protocol version: 1")

    conversion = _section(data.get("conversion", {}), "conversion", ("profile", "config"))
    config = None
    if "config" in conversion:
        config = path.parent / _string(conversion["config"], "conversion.config")
    tractseg = _section(data.get("tractseg", {}), "tractseg", ("fibers", "image"))
    image = None
    if "image" in tractseg:
        image = _string(tractseg["image"], "tractseg.image")
        if image.startswith("-"):
            raise ValueError("Invalid TractSeg image name")

    pairs = _section(data.get("bundle_pairs", {}), "bundle_pairs", BUNDLE_PAIRS)
    for bundle, target in pairs.items():
        if target != BUNDLE_PAIRS[bundle]:
            raise ValueError(f"Unsupported KUL mapping for {bundle}")
    kul = _section(data.get("kul", {}), "kul", ("tracking_mode", "counts", "anatomy", "tissue_model", "graft_mask"))
    counts = _section(kul.get("counts", {}), "kul.counts", KUL_BUNDLES)
    for name, count in counts.items():
        _positive(count, f"kul.counts.{name}")
    mode = _positive(kul.get("tracking_mode", 1), "kul.tracking_mode")
    return Protocol(
        method=_choice(data.get("method", "tractseg"), "method", METHODS),
        cores=_positive(data.get("cores", 1), "cores"),
        preprocessing=_choice(data.get("preprocessing", "historical"),
                              "preprocessing", PREPROCESSING),
        hd_bet_device=_choice(data.get("hd_bet_device", "cuda"), "hd_bet_device", ("cpu", "cuda")),
        conversion_profile=_choice(conversion.get("profile", "dcm2bids"),
                                   "conversion.profile", ("dcm2bids",)),
        conversion_config=config,
        paired_acquisition=_choice(data.get("paired_acquisition", "required"),
                                   "paired_acquisition", ("required",)),
        tractseg_fibers=_positive(tractseg.get("fibers", 5000), "tractseg.fibers"),
        tractseg_image=image,
        bundle_pairs=pairs,
        kul_counts=counts,
        kul_graft_mask=_choice(kul.get("graft_mask", "vbg"), "kul.graft_mask",
                               ("vbg", "initial_freesurfer")),
        kul_tracking_mode=_choice(mode, "kul.tracking_mode", (1,)),
        kul_tissue_model=_choice(kul.get("tissue_model", "wm_gm_csf"), "kul.tissue_model",
                                 tuple(KUL_TISSUES)),
        series=_series_rules(data.get("series", {}), "series", SHARED_ROLES),
        kul_anatomy=_series_rules(kul.get("anatomy", {}), "kul.anatomy", KUL_ANATOMY),
    )
