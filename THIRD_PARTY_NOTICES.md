# Third-party notices for DualTract

DualTract source code is available under the [Mozilla Public License 2.0](https://www.mozilla.org/MPL/2.0/). The software licence does not grant rights to the external software, model weights, templates or datasets used by the pipeline. The UCSD figures and measurements have [separate attribution and licence terms](docs/LICENSE.md).

## KUL source excerpts and adaptations

The installer uses software by Stefan Sunaert, Ahmed M. Radwan and collaborators. The following links identify the exact upstream revisions and their MPL-2.0 notices.

| Project | Source and licence | Local adaptations |
|---|---|---|
| KUL_NIS | [Source](https://github.com/KUL-Radneuron/KUL_NIS/tree/2c11248436041bffa0a63ae7f819317b03efb3ad) · [Licence](https://github.com/KUL-Radneuron/KUL_NIS/blob/2c11248436041bffa0a63ae7f819317b03efb3ad/License.txt) | Session selection, MRtrix checks, segmentation and container execution |
| KUL_VBG | [Source](https://github.com/KUL-Radneuron/KUL_VBG/tree/8ec6cee1cc15f222791d807c333daf2ff2483d78) · [Licence](https://github.com/KUL-Radneuron/KUL_VBG/blob/8ec6cee1cc15f222791d807c333daf2ff2483d78/Licence.txt) | HD-BET arguments, error handling, mask transforms and FreeSurfer paths |
| KUL_FWT | [Source](https://github.com/KUL-Radneuron/KUL_FWT/tree/f3c95d95c40cdf4fee91d4f425bd095069bbef4e) · [Licence](https://github.com/KUL-Radneuron/KUL_FWT/blob/f3c95d95c40cdf4fee91d4f425bd095069bbef4e/LICENSE.txt) | Bundle identifiers and target counts, atlas label lookup, regional masks, completion checks, multi-region tracking and filtering |

[setup/compat.py](setup/compat.py) includes upstream shell excerpts used to locate and adapt the scripts. These excerpts and the modifications are covered by MPL-2.0. Setup keeps the upstream checkouts intact and writes adapted copies to the local runtime directory. Preserve the applicable source notices when redistributing covered files. See the [licence text](LICENSE) and the [method references](README.md#credits).

## External programs and models

Setup obtains dependencies separately. The [package locks and asset lists](setup/locks/), [source revisions](setup/compat.py), [container digests](setup/images.py) and [UCSD launcher](setup/ucsd.py) identify the versions and downloads. The following notes highlight terms relevant to use and redistribution. Check each upstream licence before bundling a runtime, container, template or checkpoint.

| Component | Terms and attribution |
|---|---|
| [MRtrix3](https://github.com/MRtrix3/mrtrix3/blob/3.0.8/LICENCE.txt) | MPL-2.0 |
| [TractSeg](https://github.com/MIC-DKFZ/TractSeg) | Apache-2.0 for the software. Jakob Wasserthal's pretrained weights use CC BY 4.0 for [segmentation](https://zenodo.org/records/3518348), [endings](https://zenodo.org/records/3518331) and orientation maps [1](https://zenodo.org/records/3239216), [2](https://zenodo.org/records/3239220), [3](https://zenodo.org/records/3239221), [4](https://zenodo.org/records/3239222). |
| [FSL](https://fsl.fmrib.ox.ac.uk/fsl/docs/license.html) | The University of Oxford's standard licence limits most components to non-commercial use. Check commercial licensing with Oxford University Innovation. |
| [FreeSurfer](https://surfer.nmr.mgh.harvard.edu/fswiki/License) | Obtain a personal licence key and review the [registration terms](https://surfer.nmr.mgh.harvard.edu/registration.html). Keep the key private. |
| [DSI Studio](https://github.com/frankyeh/DSI-Studio/blob/2026.7.25/LICENSE) | Copyright 2008–2025 Fang-Cheng Yeh. The software agreement incorporates CC BY-NC-SA 4.0 and requires registration. Commercial use requires separate permission. The [Fiber Data Hub terms](docs/LICENSE.md) govern the UCSD derivatives. |
| [dcm2bids](https://pypi.org/project/dcm2bids/3.3.1/) and [Karawun](https://pypi.org/project/karawun/0.2.6.0/) | External command-line tools under GPL-3.0-or-later and Apache-2.0, respectively. |
| [FastSurfer](https://github.com/Deep-MI/FastSurfer/blob/7e5334356e5abc0b600c11d6e9890e386d176433/LICENSE) | Apache-2.0 for the software and [FastSurferVINN weights](https://zenodo.org/records/10390573). [CerebNet](https://zenodo.org/records/10390742) and [HypVINN](https://zenodo.org/records/11184216) weights use CC BY 4.0. |
| [ResSeg](https://github.com/fepegar/resseg/blob/6e61554406b8166dfaf19327567c792a7b3ae746/LICENSE) | MIT, copyright 2019 Fernando Perez-Garcia. Setup adapts local copies to use cached weights and the Colin27 template. |
| [HD-BET](https://github.com/CCI-Bonn/HD-BET) | Apache-2.0 for the software and CC BY 4.0 for the [model parameters](https://zenodo.org/records/14445620). Setup redirects the local weight cache. |

HD-GLIO-AUTO and Multi-Scale Brain Parcellator run from external images. Their contents, including third-party software and model files, retain their own terms. The research examples do not establish clinical suitability.
