# SPDX-License-Identifier: MPL-2.0
"""Non-clinical checks against the project's changing requirements."""
from pathlib import Path
import os
import shutil
import subprocess
import tempfile

from tractography.preflight import inventory
from tractography.protocol import Protocol
from compat import FILTERS
from host import FS_TOOLS

root = Path(os.environ["DUALTRACT_ROOT"])
tools = {"flirt", "bet", "fslmaths", "fslroi", "dcm2bids_scaffold", "eddy_cpu",
         "resseg", "resseg-mni", "ImageMath", "mrstats", "maskfilter", "flip_peaks",
         "Atropos", "DenoiseImage", "fast", "fslorient", "fslreorient2std", "fslstats",
         "fslswapdim", "labelconvert", "mrcalc", "mrfilter", "mrgrid", "mrhistmatch",
         "mrinfo", "mrthreshold", "tckedit", "tckmap", "tckresample", "tcksample",
         "tcksift2", "tckstats", "warpcorrect", "mrview", "KUL_mrview_figure.sh",
         "montage", "bc", "jq", "tcsh", "skopeo", *FILTERS.values()}
# The host phase stages and verifies FreeSurfer after the software audit.
# FastSurfer is called through FASTSURFER_HOME, outside PATH.
host_tools = {"docker", *FS_TOOLS}
fastsurfer = Path(os.environ["FASTSURFER_HOME"]) / "run_fastsurfer.sh"
if not fastsurfer.resolve().is_relative_to(root) or not os.access(fastsurfer, os.X_OK):
    raise SystemExit("Missing managed FastSurfer launcher")
for profile in ("historical", "extended"):
    plan = inventory(Protocol(method="both", preprocessing=profile), "dicom",
                     lesion_source="hdglio", export_dicom=True)
    tools.update(item.name for item in plan.requirements if item.kind == "tool"
                 and item.name not in host_tools and item.name != fastsurfer.name)
missing = [tool for tool in sorted(tools)
           if not shutil.which(tool) or not Path(shutil.which(tool)).is_relative_to(root)]
if missing:
    raise SystemExit(f"Missing managed tools: {missing}")
if not (root / "envs/imaging/etc/flirtsch/b02b0.cnf").is_file():
    raise SystemExit("Missing TOPUP configuration")
for tool in tools:
    if tool.startswith('KUL_'):
        subprocess.run(["bash", "-n", shutil.which(tool)], check=True)
with tempfile.TemporaryDirectory() as work:
    # Load DIPY in the same interpreter used for optic pathway filtering.
    subprocess.run(["kul-fbc", "-h"], cwd=work, check=True, stdout=subprocess.DEVNULL, timeout=100)
    for tool, flags in {
        "dcm2bids": ["-d", "-p", "-s", "-c", "-o"],
        "TractSeg": ["--raw_diffusion_input", "--bvals", "--bvecs", "--output_type"],
        "Tracking": ["--tracking_dir", "--tracking_format", "--bundles", "--nr_fibers"],
        "hd-bet": ["--save_bet_mask", "--disable_tta"],
        "resseg": ["--tta-iterations", "--transform-mni"],
        "resseg-mni": ["--transform-path"],
        "importTractography": ["--dicom-template", "--output-dir", "--tract-files"],
        "scil_tractogram_filter_by_roi": ["--drawn_roi", "--reference"],
        "scil_tractogram_detect_loops": ["--reference"],
        "scil_bundle_reject_outliers": ["--alpha", "--reference"],
        "scil_tractogram_smooth": ["--gaussian", "--reference"],
    }.items():
        text = subprocess.check_output([tool, "--help"], cwd=work, text=True, timeout=100)
        for flag in flags:
            if flag not in text:
                raise SystemExit(f"{tool} missing {flag}")
    for tool, flag in [("flirt", "-version"), ("mrconvert", "-version"),
                       ("dwifslpreproc", "-version"), ("antsRegistration", "--version"),
                       ("dcm2niix", "--version")]:
        subprocess.run([tool, flag], cwd=work, timeout=30, check=True, stdout=subprocess.DEVNULL)
print(f"Verified {len(tools)} managed commands on PATH and selected CLI contracts.")
