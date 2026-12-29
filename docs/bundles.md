# Bundle names

Use these case-sensitive names with [DualTract](../README.md#choosing-tracts). Each side counts as one bundle.

## KUL

The first column lists every active bundle in the [pinned KUL_FWT region driver](https://github.com/KUL-Radneuron/KUL_FWT/blob/f3c95d95c40cdf4fee91d4f425bd095069bbef4e/KUL_FWT_make_VOIs.sh). For `--method both`, use a name in the last column. A dash means DualTract has no preset pairing for that bundle. Pairing lets you compare the two reconstructions. The methods can define a tract differently.

The [DualTract catalogue](../tractography/kul_bundles.py) takes its streamline targets from [KUL’s example configuration](https://github.com/KUL-Radneuron/KUL_FWT/blob/f3c95d95c40cdf4fee91d4f425bd095069bbef4e/KUL_FWT_tracks_list.txt) and uses 5,000 for the 13 active definitions missing from that file. Filtering can reduce the final counts.

| KUL ID | Target streamlines | Paired TractSeg name |
|---|---:|---|
| `CST_LT` | 10000 | `CST_left` |
| `CST_RT` | 10000 | `CST_right` |
| `M1_CST_LT` | 5000 | — |
| `M1_CST_RT` | 5000 | — |
| `PyT_all_LT` | 20000 | — |
| `PyT_all_RT` | 20000 | — |
| `PyT_PMC_LT` | 10000 | — |
| `PyT_PMC_RT` | 10000 | — |
| `PyT_SMA_LT` | 10000 | — |
| `PyT_SMA_RT` | 10000 | — |
| `ML_LT` | 8000 | — |
| `ML_RT` | 8000 | — |
| `AF_all_LT` | 10000 | `AF_left` |
| `AF_all_RT` | 10000 | `AF_right` |
| `AF_wprecentral_LT` | 10000 | — |
| `AF_wprecentral_RT` | 10000 | — |
| `FAT_LT` | 8000 | — |
| `FAT_RT` | 8000 | — |
| `SLF_all_LT` | 20000 | — |
| `SLF_all_RT` | 20000 | — |
| `SLF_I_LT` | 7000 | `SLF_I_left` |
| `SLF_I_RT` | 7000 | `SLF_I_right` |
| `SLF_IId_LT` | 5000 | — |
| `SLF_IId_RT` | 5000 | — |
| `SLF_IIv_LT` | 5000 | — |
| `SLF_IIv_RT` | 5000 | — |
| `SLF_III_LT` | 6000 | `SLF_III_left` |
| `SLF_III_RT` | 6000 | `SLF_III_right` |
| `IFOF_LT` | 10000 | `IFO_left` |
| `IFOF_RT` | 10000 | `IFO_right` |
| `ILF_LT` | 10000 | `ILF_left` |
| `ILF_RT` | 10000 | `ILF_right` |
| `MdLF_LT` | 10000 | — |
| `MdLF_RT` | 10000 | — |
| `OR_LT` | 10000 | `OR_left` |
| `OR_RT` | 10000 | `OR_right` |
| `OR_occlobe_LT` | 20000 | — |
| `OR_occlobe_RT` | 20000 | — |
| `OT_LT` | 5000 | — |
| `OT_RT` | 5000 | — |
| `IPLFus_LT` | 5000 | — |
| `IPLFus_RT` | 5000 | — |
| `VOFc_LT` | 5000 | — |
| `VOFc_RT` | 5000 | — |
| `SRF_LT` | 5000 | — |
| `SRF_RT` | 5000 | — |
| `UF_LT` | 10000 | `UF_left` |
| `UF_RT` | 10000 | `UF_right` |
| `CCing_LT` | 10000 | — |
| `CCing_RT` | 10000 | — |
| `TCing_LT` | 8000 | — |
| `TCing_RT` | 8000 | — |
| `Fx_LT` | 8000 | `FX_left` |
| `Fx_RT` | 8000 | `FX_right` |
| `SAF_LT` | 10000 | — |
| `SAF_RT` | 10000 | — |
| `TIF_LT` | 8000 | — |
| `TIF_RT` | 8000 | — |
| `ThR_Sup_LT` | 10000 | `STR_left` |
| `ThR_Sup_RT` | 10000 | `STR_right` |
| `ThR_Ant_LT` | 10000 | `ATR_left` |
| `ThR_Ant_RT` | 10000 | `ATR_right` |
| `ThR_Inf_LT` | 8000 | — |
| `ThR_Inf_RT` | 8000 | — |
| `ThR_Par_LT` | 10000 | — |
| `ThR_Par_RT` | 10000 | — |
| `MCP_LT` | 10000 | — |
| `MCP_RT` | 10000 | — |
| `ICP_LT` | 5000 | `ICP_left` |
| `ICP_RT` | 5000 | `ICP_right` |
| `DRT_LT` | 8000 | — |
| `DRT_RT` | 8000 | — |
| `Ant_Comm` | 10000 | `CA` |
| `Post_Comm` | 5000 | — |
| `CC_PreF_Comm` | 20000 | — |
| `CC_PMandSM_Comm` | 20000 | — |
| `CC_Motor_Comm` | 20000 | — |
| `CC_Sensory_Comm` | 20000 | — |
| `CC_Parietal_Comm` | 20000 | — |
| `CC_Occipital_Comm` | 20000 | — |
| `CC_Temporal_Comm` | 20000 | — |
| `dHippo_Comm` | 5000 | — |

### Definitions to review

Two details in the pinned KUL driver warrant particular attention before interpreting results. DualTract preserves the upstream choices in both cases.

- [`Post_Comm`](https://github.com/KUL-Radneuron/KUL_FWT/blob/f3c95d95c40cdf4fee91d4f425bd095069bbef4e/KUL_FWT_make_VOIs.sh#L4545-L4553) uses the same left-sided masks for its second and third inclusion regions.
- [`SRF_RT`](https://github.com/KUL-Radneuron/KUL_FWT/blob/f3c95d95c40cdf4fee91d4f425bd095069bbef4e/KUL_FWT_make_VOIs.sh#L3651-L3653) lists fusiform labels whose numeric IDs differ from those in the scale-3 atlas. DualTract follows the driver's numeric IDs when resolving atlas regions.

## TractSeg

These are the 72 default bundles returned by TractSeg’s `get_bundle_names("All")` after removing the background class. See [TractSeg’s bundle names](https://github.com/MIC-DKFZ/TractSeg#bundle-names) for anatomical descriptions.

```text
AF_left
AF_right
ATR_left
ATR_right
CA
CC_1
CC_2
CC_3
CC_4
CC_5
CC_6
CC_7
CG_left
CG_right
CST_left
CST_right
MLF_left
MLF_right
FPT_left
FPT_right
FX_left
FX_right
ICP_left
ICP_right
IFO_left
IFO_right
ILF_left
ILF_right
MCP
OR_left
OR_right
POPT_left
POPT_right
SCP_left
SCP_right
SLF_I_left
SLF_I_right
SLF_II_left
SLF_II_right
SLF_III_left
SLF_III_right
STR_left
STR_right
UF_left
UF_right
CC
T_PREF_left
T_PREF_right
T_PREM_left
T_PREM_right
T_PREC_left
T_PREC_right
T_POSTC_left
T_POSTC_right
T_PAR_left
T_PAR_right
T_OCC_left
T_OCC_right
ST_FO_left
ST_FO_right
ST_PREF_left
ST_PREF_right
ST_PREM_left
ST_PREM_right
ST_PREC_left
ST_PREC_right
ST_POSTC_left
ST_POSTC_right
ST_PAR_left
ST_PAR_right
ST_OCC_left
ST_OCC_right
```
