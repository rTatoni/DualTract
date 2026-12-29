# DualTract

I developed DualTract as part of my thesis to investigate how reliably **KUL** and **TractSeg** reconstruct white matter pathways in patients with brain tumours. I was particularly interested in how the two methods handle tumour-related changes in anatomy, a common source of tracking errors.

I focused on the **corticospinal tract (CST)**, a major motor pathway, because the patient scheduled for surgery had a tumour close to it. I automated the imaging workflow, from selecting the MRI series and preparing the diffusion data to reconstructing the tracts and aligning them with the patient’s anatomy. I then compared each method’s reconstruction of the CST with findings from **direct electrical stimulation (DES)** during surgery.

This repository contains the Python command-line pipeline I developed for the imaging workflow. It can [reconstruct multiple tracts in one run](#choosing-tracts). The [interactive example](#example-results) compares both methods on public MRI scans from a different patient. **Intraoperative validation is outside the scope of this repository.**

[How it works](#how-it-works) · [Code structure](#code-structure) · [Installation](#installation) · [Usage](#usage) · [Open viewer][cst-viewer] · [Example results](#example-results) · [Tests](#tests) · [Licensing and citation](#licensing-and-citation)

## How it works

DualTract selects and converts series from a DICOM study or reads NIfTI files directly. For raw data, it denoises the diffusion images, removes Gibbs ringing and uses an opposite phase-encoding acquisition for distortion correction. For previously corrected images, it verifies the processing record, image geometry, gradients and file hashes before reusing the data.

| Method | How it reconstructs bundles | Supported targets |
|---|---|---|
| `tractseg` | Predicts bundle masks, endpoints and local tract orientations from diffusion peaks, then tracks streamlines. | Any combination of the [72 default bundles](#choosing-tracts) |
| `kul` | Uses lesion-aware anatomical processing and brain parcellation to define regions that guide and filter diffusion tractography. | Any combination of the [82 KUL bundles](docs/bundles.md#kul) |
| `both` | Runs KUL and then TractSeg on the shared diffusion data. | Any combination of the [25 paired names](docs/bundles.md#kul) |

DualTract saves one MRtrix `.tck` file per bundle and method in native diffusion space. Each file contains streamlines, the three-dimensional paths estimated from the diffusion signal. DualTract can also align the streamlines to the subject’s T1-weighted image and export them as DICOM objects.

```mermaid
flowchart TD
    A["DICOM study"] --> B["Select series and convert"]
    B --> C["Paired diffusion correction"]
    D["Raw NIfTI and reverse reference"] --> C
    C --> E["Shared diffusion images and gradients"]
    F["Verified corrected NIfTI"] --> E
    E --> K["KUL with structural MRI"]
    E --> S["TractSeg"]
    K --> L["Native KUL bundles"]
    S --> M["Native TractSeg bundles"]
    L -.-> R["Optional alignment to native T1"]
    M -.-> R
    R -.-> X["Optional DICOM export"]
```

**Research use only.** Review the bundles and alignment visually. Anatomical accuracy, intake of original scanner DICOM and acceptance by clinical workstations remain unverified.

## Code structure

The [`tractography/`](tractography/) package coordinates external imaging tools. Start with [`unified.py`](tractography/unified.py) to follow an examination from input checks through reconstruction and export.

| Stage | Main files | Responsibility |
|---|---|---|
| Installation | [`setup.sh`](setup.sh), [`setup/`](setup/), [`setup/locks/`](setup/locks/) | Create the environments, fetch pinned tools and weights, and verify the installation. |
| Configuration | [`cli.py`](tractography/cli.py), [`protocol.py`](tractography/protocol.py), [`kul_bundles.py`](tractography/kul_bundles.py), [`preflight.py`](tractography/preflight.py) | Combine command-line options with the YAML protocol and check the tools needed for the requested stages. |
| Shared preparation | [`conversion.py`](tractography/conversion.py), [`nifti.py`](tractography/nifti.py), [`correction.py`](tractography/correction.py), [`extended.py`](tractography/extended.py) | Select and convert DICOM series or validate NIfTI inputs, then prepare the diffusion data. |
| Reconstruction | [`kul_tracking.py`](tractography/kul_tracking.py), [`tractseg.py`](tractography/tractseg.py) | Coordinate the KUL anatomy, modelling and tracking modules or run TractSeg prediction and tracking. |
| Alignment and export | [`registration.py`](tractography/registration.py), [`alignment.py`](tractography/alignment.py), [`dicom_export.py`](tractography/dicom_export.py) | Estimate a shared rigid transform, map streamlines into T1 space and validate DICOM output. |
| Run management | [`workflow.py`](tractography/workflow.py), [`completion.py`](tractography/completion.py), [`recovery.py`](tractography/recovery.py) | Record commands and stage status, verify outputs and decide which completed stages can be reused. |

## Installation

DualTract requires Linux x86-64, Bash, Python 3.10+ with the `tarfile` data filter, Conda with SHA-256 support for explicit package files, Git, curl and HTTPS access. Allow roughly 150 GB for a full installation, caches and working files.

Run setup from the repository root. It installs DualTract in editable mode, so keep the checkout in place. The default installation directory is `$HOME/.local/share/dualtract`. To change it, set `DUALTRACT_ROOT` before setup to an empty directory outside the checkout with no spaces or colons.

### Native TractSeg

This option runs without a container service or a FreeSurfer licence.

```bash
./setup.sh --without-images
./setup.sh --check --without-images
```

### KUL or both methods

Set `FS_LICENSE` to the path of a readable FreeSurfer licence file. Choose one backend and run its installation and verification commands.

| Backend | Requirements | Install | Verify |
|---|---|---|---|
| Rootless | Bubblewrap (`bwrap`), `dpkg-deb`, unprivileged user namespaces and an NVIDIA GPU | `./setup.sh --rootless` | `./setup.sh --check --rootless` |
| Docker | Local Docker daemon and NVIDIA runtime for automatic segmentation | `./setup.sh --load-images` | `./setup.sh --check` |

If you installed an earlier CST-only version of DualTract, rerun the installation command for your backend to refresh the KUL drivers and install the optic pathway filter launcher.

The rootless launcher uses GPU 0 and looks for driver libraries in `/usr/lib/x86_64-linux-gnu`. Setup reports unmet host requirements with exit code 2. See [third-party software terms](THIRD_PARTY_NOTICES.md) for licence and registration requirements.

### Activate the environment

After installation and in each new shell, run

```bash
source "${DUALTRACT_ROOT:-$HOME/.local/share/dualtract}/activate.sh"
dualtract --help
```

The commands `dualtract` and `python -m tractography` accept the same arguments.

## Usage

Each examination needs a native T1-weighted image. Replace the paths below with your own files. Keep scans, local protocols, logs and outputs outside the repository or in the Git-ignored `private/` directory. Choose a **new output directory** for each fresh run.

### Choosing tracts

Pass one or more names after `--bundles`, separated by spaces. Names are case-sensitive. Left and right count separately. List each bundle once, even if you want to reconstruct the entire set. The keyword `all` is unavailable.

| Method | Where to find every accepted name | Example |
|---|---|---|
| `kul` | [82 KUL IDs and their default streamline targets](docs/bundles.md#kul) | `--bundles AF_all_LT DRT_RT CC_Motor_Comm` |
| `tractseg` | [72 TractSeg names](docs/bundles.md#tractseg) and [their anatomical descriptions](https://github.com/MIC-DKFZ/TractSeg#bundle-names) | `--bundles AF_left CST_right CC_3` |
| `both` | [25 TractSeg names in the last column of the KUL table](docs/bundles.md#kul) | `--bundles AF_left CST_right OR_left` |

For KUL alone, use the IDs from the [region definitions in the pinned KUL_FWT driver](https://github.com/KUL-Radneuron/KUL_FWT/blob/f3c95d95c40cdf4fee91d4f425bd095069bbef4e/KUL_FWT_make_VOIs.sh). KUL’s sample configuration differs from this driver. For example, the driver defines `SLF_IId_LT` and `SLF_IIv_LT` separately and uses `VOFc_LT`. The same naming applies on the right. See the [notes on two KUL region definitions](docs/bundles.md#definitions-to-review) before interpreting `Post_Comm` or `SRF_RT`. DualTract uses 5,000 streamlines as the target for each definition missing from the sample configuration. Override any target by its KUL ID in `kul.counts` in the [protocol](protocol.example.yaml).

For a comparison, `AF_left` selects `AF_all_LT` in KUL and `AF_left` in TractSeg. Both output files are named `AF_left.tck` in their respective method directories. KUL alone also accepts these paired names, including `CST_left` and `CST_right`. The optional `bundle_pairs` section checks the pairings in a protocol against the built-in table. A pairing does not imply identical anatomical boundaries. Use `--method kul` for any KUL bundle without a paired name.

### Reconstruct both CSTs from raw NIfTI

For a TractSeg run, the following example assumes these files are in `private/scans/`.

| Files | Contents |
|---|---|
| `dwi.nii.gz`, `dwi.bval`, `dwi.bvec` | 4D diffusion image and matching FSL gradients |
| `reverse_b0.nii.gz` | Opposite phase-encoding b0 reference on the same grid |
| `dwi.json`, `reverse_b0.json` | Opposite `PhaseEncodingDirection` values and matching `TotalReadoutTime` in seconds |
| `T1w.nii.gz` | Native structural image from the same examination |

```bash
dualtract --method tractseg \
  --raw private/scans/dwi.nii.gz --reverse private/scans/reverse_b0.nii.gz \
  --t1 private/scans/T1w.nii.gz --bundles CST_left CST_right \
  --out private/raw-run
```

The resulting bundles are `private/raw-run/tractseg/native/CST_left.tck` and `CST_right.tck`. Use `--fibers` to change the TractSeg target from 5,000 streamlines per bundle. If the primary image lacks phase or readout metadata, supply `--pe-dir` or `--readout`. The reverse image still needs its JSON sidecar.

### Run KUL alone or with TractSeg

Copy the [example protocol](protocol.example.yaml) to `private/protocol.yaml`. Review the bundle mappings, streamline targets and tissue model. The default three-tissue model needs a b0 volume and at least two nonzero diffusion shells. For a two-tissue fit with one nonzero shell, set `kul.tissue_model` to `wm_csf`.

For automatic lesion segmentation with NIfTI input, create `private/anatomy.json` with paths to the postcontrast T1, T2 and FLAIR images. Relative paths resolve from the JSON file.

```json
{
  "t1ce": "scans/T1w_post.nii.gz",
  "t2": "scans/T2w.nii.gz",
  "flair": "scans/FLAIR.nii.gz"
}
```

For example, to reconstruct three bundles with KUL alone, run

```bash
dualtract --method kul --config private/protocol.yaml \
  --raw private/scans/dwi.nii.gz --reverse private/scans/reverse_b0.nii.gz \
  --t1 private/scans/T1w.nii.gz --kul-anatomy private/anatomy.json \
  --bundles AF_all_LT DRT_RT CC_Motor_Comm --out private/kul-run
```

To compare both methods on the same examination, run

```bash
dualtract --method both --config private/protocol.yaml \
  --raw private/scans/dwi.nii.gz --reverse private/scans/reverse_b0.nii.gz \
  --t1 private/scans/T1w.nii.gz --kul-anatomy private/anatomy.json \
  --bundles CST_left CST_right --align --out private/both-run
```

Command-line options override protocol settings. The optional `--preprocessing extended` profile adds brain extraction, bias correction and signal drift correction where needed.

### Start from DICOM

For one exported MR study, save a copy of the [protocol template](protocol.example.yaml) as `private/protocol.yaml`. Match its series labels to your study and set `conversion.config` to a reviewed dcm2bids JSON file. The template includes a sample rule. Give each required series a unique rule. TractSeg needs `t1`, `dwi` and `reverse`. The KUL example also needs `t1ce`, `t2` and `flair`.

```bash
dualtract --dicom private/exam --config private/protocol.yaml \
  --subject test --session 07 --method both --bundles CST_left CST_right \
  --align --out private/dicom-run
```

### Start from corrected NIfTI

Supply the corrected image, its matching gradients and a [processing record](tractography/nifti.py) documenting the corrections and file hashes. For compatible DSI Studio `.sz` files, the [export helper](tractography/dsi.py) generates the image, gradients and version 2 record together.

```bash
dualtract --method tractseg --preprocessed private/export/native.nii.gz \
  --processing-record private/export/processing.json --t1 private/scans/T1w.nii.gz \
  --bundles CST_left CST_right --out private/corrected-run
```

### Inspect outputs and resume a run

Start with `status.json` in the output directory. It lists the state of each method, bundle paths and coordinate space. A run with `--method both --align` produces the following layout, with intermediate files omitted.

```text
both-run/
├── status.json
├── shared/           # Diffusion preparation
├── registration/     # Shared diffusion-to-T1 transform
├── kul/
│   ├── status.json
│   ├── native/       # CST_left.tck and CST_right.tck
│   └── aligned/      # Bundles in T1 space
└── tractseg/
    ├── status.json
    ├── native/
    └── aligned/
```

- **Resume** by repeating the original command with the same `--out` and adding `--resume`. DualTract verifies saved stages and rebuilds missing or changed results.
- **Export DICOM** with `--export-dicom` for DICOM input or `--export-template` followed by a matching T1 DICOM file for NIfTI input. The T1 NIfTI sidecar must include `SeriesInstanceUID`. Both options imply alignment and write to each method’s `dicom/` directory.

## Example results

**[Open the interactive CST and tumour viewer][cst-viewer]** · [Offline HTML](docs/cst-viewer.html) (7.2 MiB)

[![KUL and TractSeg on the same axial post-contrast T1 slice, with the left CST in cyan, right CST in orange and KUL solid tissue outlined in pink](docs/cst-viewer.png)][cst-viewer]

[cst-viewer]: https://rtatoni.github.io/DualTract/

Scroll through matching slices from **UCSD-PTGBM `sub-0106_ses-01`**. Switch between the pre-contrast T1, registered post-contrast T1 and registered mean b0. Cyan marks the left CST and orange the right. The viewer scales streamline density independently for each bundle.

The viewer opens on the **post-contrast T1** with **KUL · HD-GLIO solid tissue** outlined in pink. Switch to **UCSD · BraTS enhancing tumor** to compare the two contours on the same slice. Clear **Outline only** to fill the mask, or use **Jump to mask** to find its largest cross-section.

Both panels show the same selected mask. KUL used the broader **HD-GLIO total lesion** for grafting. The [UCSD cellular tumour annotations](https://www.cancerimagingarchive.net/collection/ucsd-ptgbm/) cover a different target. The total cellular mask includes both enhancing and non-enhancing tissue.

> **Runtime on this workstation.** From launch to the first T1 overlays, this run took **13 h 04 min 19 s** on an AMD Ryzen 7 3700X (8 cores, 16 threads), 32 GiB of RAM and an NVIDIA GeForce RTX 3070 Ti (8 GiB VRAM), running Ubuntu 26.04 LTS. DualTract used eight CPU cores and the rootless KUL backend.
>
> KUL ran first (**13 h 00 min 49 s**), including lesion segmentation, grafting and brain parcellation. TractSeg followed (**2 min 47 s**). The total also includes diffusion export, shared preparation, T1 alignment, comparison and rendering. The software was already installed and the diffusion data were already corrected. These timings describe one examination. Anatomy, hardware and preprocessing requirements can change the runtime substantially.

### Measurements

Both methods targeted 5,000 streamlines per side on the same 28-volume diffusion acquisition. The table shows the final bundles.

| CST | KUL streamlines | TractSeg streamlines | KUL median length | TractSeg median length | Dice overlap |
|---|---:|---:|---:|---:|---:|
| Left | 4,914 | 5,000 | 110.89 mm | 105.20 mm | 0.502 |
| Right | 4,802 | 5,000 | 107.94 mm | 103.84 mm | 0.475 |

The [comparison script](setup/compare.py) measured overlap in native diffusion space before T1 alignment. It used MRtrix `tckmap -precise` to count voxels traversed by each bundle. Dice ranges from 0 (no shared voxels) to 1 (identical sets). [Full measurements and tractogram hashes](docs/cst-comparison.json) include voxel counts. **Agreement between methods cannot establish anatomical accuracy.**

**Image source.** The MRI data for this comparison came from [UCSD-PTGBM, version 3](https://doi.org/10.7937/fwv2-dt74) by Gagnon et al. (2025), distributed by The Cancer Imaging Archive under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The corrected diffusion data came from [Fiber Data Hub](https://github.com/data-nih/tcia/releases/tag/ucsd-ptgbm) ([Yeh, 2025](https://doi.org/10.1038/s41592-025-02762-8)). We acknowledge ACCESS allocation **CIS200026**.

See the [data attribution notice](docs/LICENSE.md) for the full citation, processing details and reuse terms.

## Tests

Run the [regression tests](tests/) in the activated environment.

```bash
python -m unittest discover -s tests -v
```

For tests and CLI help alone, install with `./setup.sh --core-only` and run `source "${DUALTRACT_ROOT:-$HOME/.local/share/dualtract}/activate-core.sh"`. The suite uses small fixtures, and the launcher tests simulate reconstruction. The KUL driver tests skip when the driver is unavailable. The catalogue describes software support. The [example results](#example-results) cover only the CST. Other tracts have not been validated on patient scans here.

A separate CPU TractSeg test exercised bilateral CST tracking, T1 alignment and DICOM export using reconstructed DICOM headers with images from [Aerts and Marinazzo, BTC_preop, OpenNeuro 5.0.1](https://doi.org/10.18112/openneuro.ds001226.v5.0.1).

## Licensing and citation

**Software author** — Riccardo Tatoni · [Software citation](CITATION.cff)

| Material | Licence |
|---|---|
| DualTract source code, setup scripts, protocols and tests | [Mozilla Public License 2.0](LICENSE) |
| UCSD viewer data, figures and comparison measurements in this README and `docs/` | [CC BY-SA 4.0](docs/LICENSE.md), where applicable |
| Third-party software, containers, model weights and templates | [Separate upstream terms](THIRD_PARTY_NOTICES.md) |

## Credits

Ahmed M. Radwan, Stefan Sunaert and colleagues developed [KUL_NIS](https://github.com/KUL-Radneuron/KUL_NIS), [KUL_VBG](https://github.com/KUL-Radneuron/KUL_VBG) and [KUL_FWT](https://github.com/KUL-Radneuron/KUL_FWT). See [lesion filling](https://doi.org/10.1016/j.neuroimage.2021.117731) and [region-based tractography](https://doi.org/10.1016/j.neuroimage.2022.119029).

Jakob Wasserthal, Peter Neher and Klaus H. Maier-Hein introduced [TractSeg](https://github.com/MIC-DKFZ/TractSeg) for [bundle segmentation](https://doi.org/10.1016/j.neuroimage.2018.07.070). With Dusan Hirjak they described [orientation mapping and tracking](https://doi.org/10.1016/j.media.2019.101559).
