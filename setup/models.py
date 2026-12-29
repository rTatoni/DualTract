# SPDX-License-Identifier: MPL-2.0
"""Test loading without processing a scan or downloading anything."""
import os
from pathlib import Path
import sys
import torch
import torchio
import ants
from tractseg.libs.system_config import SystemConfig
from resseg.model import ressegnet
from HD_BET.hd_bet_prediction import get_hdbet_predictor, folder_with_parameter_files

root = Path(os.environ['DUALTRACT_ROOT'])
if not hasattr(torchio.io, '_from_itk_convention'):
    raise SystemExit("Incompatible TorchIO for resseg-mni")
ressegnet()
weights = sorted(Path(SystemConfig.WEIGHTS_DIR).glob("pretrained_weights_*.npz"))
if len(weights) != 6:
    raise SystemExit("Expected six TractSeg weight files")
for path in weights:
    if not torch.load(path, weights_only=True, map_location="cpu").get("unet"):
        raise SystemExit(f"Empty TractSeg state: {path.name}")
if not Path(folder_with_parameter_files).is_relative_to(root):
    raise SystemExit("HD-BET using an unmanaged model cache")
get_hdbet_predictor(device=torch.device("cpu"))
sys.path.insert(0, os.environ["FASTSURFER_HOME"])
from FastSurferCNN.utils.checkpoint import get_checkpoint_path
if len(list((root / 'runtime/FastSurfer/checkpoints').glob('*.pkl'))) != 9:
    raise SystemExit("Expected nine FastSurfer checkpoints")
print("Local model checks passed. PyTorch", torch.__version__,
      torch.cuda.get_device_name(0) if torch.cuda.is_available() else "CPU only")
