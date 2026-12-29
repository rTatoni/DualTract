# SPDX-License-Identifier: MPL-2.0
"""Active KUL_FWT mode 1 definitions at the revision pinned in kul_regions.

Counts follow KUL_FWT_tracks_list.txt where present. DualTract uses 5000
for definitions absent from that file. A TractSeg name pairs outputs for
comparison without assuming identical anatomical definitions.
"""
from typing import NamedTuple


class Bundle(NamedTuple):
    count: int
    inclusions: int
    tractseg: str | None = None


KUL_BUNDLES = {
    "CST_LT": Bundle(10000, 2, "CST_left"),
    "CST_RT": Bundle(10000, 2, "CST_right"),
    "M1_CST_LT": Bundle(5000, 2),
    "M1_CST_RT": Bundle(5000, 2),
    "PyT_all_LT": Bundle(20000, 2),
    "PyT_all_RT": Bundle(20000, 2),
    "PyT_PMC_LT": Bundle(10000, 2),
    "PyT_PMC_RT": Bundle(10000, 2),
    "PyT_SMA_LT": Bundle(10000, 2),
    "PyT_SMA_RT": Bundle(10000, 2),
    "ML_LT": Bundle(8000, 3),
    "ML_RT": Bundle(8000, 3),
    "AF_all_LT": Bundle(10000, 2, "AF_left"),
    "AF_all_RT": Bundle(10000, 2, "AF_right"),
    "AF_wprecentral_LT": Bundle(10000, 2),
    "AF_wprecentral_RT": Bundle(10000, 2),
    "FAT_LT": Bundle(8000, 2),
    "FAT_RT": Bundle(8000, 2),
    "SLF_all_LT": Bundle(20000, 2),
    "SLF_all_RT": Bundle(20000, 2),
    "SLF_I_LT": Bundle(7000, 2, "SLF_I_left"),
    "SLF_I_RT": Bundle(7000, 2, "SLF_I_right"),
    "SLF_IId_LT": Bundle(5000, 2),
    "SLF_IId_RT": Bundle(5000, 2),
    "SLF_IIv_LT": Bundle(5000, 2),
    "SLF_IIv_RT": Bundle(5000, 2),
    "SLF_III_LT": Bundle(6000, 2, "SLF_III_left"),
    "SLF_III_RT": Bundle(6000, 2, "SLF_III_right"),
    "IFOF_LT": Bundle(10000, 2, "IFO_left"),
    "IFOF_RT": Bundle(10000, 2, "IFO_right"),
    "ILF_LT": Bundle(10000, 2, "ILF_left"),
    "ILF_RT": Bundle(10000, 2, "ILF_right"),
    "MdLF_LT": Bundle(10000, 2),
    "MdLF_RT": Bundle(10000, 2),
    "OR_LT": Bundle(10000, 2, "OR_left"),
    "OR_RT": Bundle(10000, 2, "OR_right"),
    "OR_occlobe_LT": Bundle(20000, 2),
    "OR_occlobe_RT": Bundle(20000, 2),
    "OT_LT": Bundle(5000, 2),
    "OT_RT": Bundle(5000, 2),
    "IPLFus_LT": Bundle(5000, 2),
    "IPLFus_RT": Bundle(5000, 2),
    "VOFc_LT": Bundle(5000, 2),
    "VOFc_RT": Bundle(5000, 2),
    "SRF_LT": Bundle(5000, 2),
    "SRF_RT": Bundle(5000, 2),
    "UF_LT": Bundle(10000, 2, "UF_left"),
    "UF_RT": Bundle(10000, 2, "UF_right"),
    "CCing_LT": Bundle(10000, 2),
    "CCing_RT": Bundle(10000, 2),
    "TCing_LT": Bundle(8000, 2),
    "TCing_RT": Bundle(8000, 2),
    "Fx_LT": Bundle(8000, 2, "FX_left"),
    "Fx_RT": Bundle(8000, 2, "FX_right"),
    "SAF_LT": Bundle(10000, 2),
    "SAF_RT": Bundle(10000, 2),
    "TIF_LT": Bundle(8000, 2),
    "TIF_RT": Bundle(8000, 2),
    "ThR_Sup_LT": Bundle(10000, 2, "STR_left"),
    "ThR_Sup_RT": Bundle(10000, 2, "STR_right"),
    "ThR_Ant_LT": Bundle(10000, 2, "ATR_left"),
    "ThR_Ant_RT": Bundle(10000, 2, "ATR_right"),
    "ThR_Inf_LT": Bundle(8000, 2),
    "ThR_Inf_RT": Bundle(8000, 2),
    "ThR_Par_LT": Bundle(10000, 2),
    "ThR_Par_RT": Bundle(10000, 2),
    "MCP_LT": Bundle(10000, 2),
    "MCP_RT": Bundle(10000, 2),
    "ICP_LT": Bundle(5000, 2, "ICP_left"),
    "ICP_RT": Bundle(5000, 2, "ICP_right"),
    "DRT_LT": Bundle(8000, 4),
    "DRT_RT": Bundle(8000, 4),
    "Ant_Comm": Bundle(10000, 3, "CA"),
    "Post_Comm": Bundle(5000, 3),
    "CC_PreF_Comm": Bundle(20000, 3),
    "CC_PMandSM_Comm": Bundle(20000, 3),
    "CC_Motor_Comm": Bundle(20000, 3),
    "CC_Sensory_Comm": Bundle(20000, 3),
    "CC_Parietal_Comm": Bundle(20000, 3),
    "CC_Occipital_Comm": Bundle(20000, 3),
    "CC_Temporal_Comm": Bundle(20000, 3),
    "dHippo_Comm": Bundle(5000, 3),
}

BUNDLE_PAIRS = {spec.tractseg: name for name, spec in KUL_BUNDLES.items() if spec.tractseg}
