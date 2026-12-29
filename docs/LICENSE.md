# DualTract example data and figures

Riccardo Tatoni shares the following UCSD-PTGBM derivatives under the [Creative Commons Attribution-ShareAlike 4.0 International licence](https://creativecommons.org/licenses/by-sa/4.0/) (CC BY-SA 4.0). A [copy of the legal text](CC-BY-SA-4.0.txt) is included.

- The display data embedded in the [interactive viewer](cst-viewer.html), its [preview](cst-viewer.png) and the [comparison measurements and hashes](cst-comparison.json) for `sub-0106_ses-01`
- The corresponding figures and measurements in the [README](../README.md#example-results)
- The earlier [KUL projections](kul.png), [TractSeg projections](tractseg.png) and [measurements](comparison.json) for `sub-0002_ses-01`

This notice applies to rights held by the contributors and does not create exclusive rights in individual facts or numbers. The [software licence](../LICENSE) covers the code separately.

## Source and changes

The source is [UCSD-PTGBM](https://www.cancerimagingarchive.net/collection/ucsd-ptgbm/) from The Cancer Imaging Archive (TCIA), available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) and subject to the [TCIA data usage policy](https://www.cancerimagingarchive.net/data-usage-policies-and-restrictions/). The [Fiber Data Hub release](https://github.com/data-nih/tcia/releases/tag/ucsd-ptgbm) supplies derivative data under CC BY-SA 4.0, including the [diffusion file release](https://github.com/data-nih/tcia/releases/tag/ucsd-ptgbm_3).

For both examples, DualTract exported the corrected diffusion measurements and gradients from a DSI Studio `.sz` file. The [comparison script](../setup/compare.py) computed streamline counts, median lengths, voxel occupancy, Dice overlap and file hashes in native diffusion space.

For `sub-0106_ses-01`, DualTract ran KUL and TractSeg sequentially and mapped both sets of corticospinal tracts to the pre-contrast T1 with one rigid transform. The viewer contains 8-bit display volumes of the pre-contrast T1, registered post-contrast T1 and mean b0, four independently scaled streamline density maps and six binary masks. The [UCSD release](https://github.com/data-nih/tcia/releases/tag/ucsd-ptgbm_2) supplies the anatomical images, the total, enhancing and non-enhancing cellular tumour masks and the BraTS segmentation. The viewer extracts the enhancing region from BraTS label 3. KUL generated the HD-GLIO solid-tissue and total lesion masks. The viewer initially displays the solid-tissue contour. KUL used the total lesion for grafting.

The earlier `sub-0002_ses-01` figures show sampled streamlines over projections of the mean b0 image. The source providers have not endorsed either comparison.

## Attribution for reuse

Credit Riccardo Tatoni for the DualTract viewer data, figures and measurements, retain the source credits and acknowledgements below, link to the applicable licences and describe any further changes. Distribute adaptations of the licensed material under CC BY-SA 4.0 or a compatible licence. Respect participant privacy and the TCIA policy. Do not attempt to identify or contact participants.

**Required dataset citation**

Gagnon, L., Gupta, D., Mastorakos, G., White, N., Goodwill, V., McDonald, C., Beaumont, T., Conlin, C., Seibert, T., Nguyen, U., Hattangadi-Gluth, J., Kesari, S., Schulte, J., Piccioni, D., Schmainda, K., Farid, N., Dale, A., Rudie, J. (2025). *The University of California San Diego annotated post-treatment high-grade glioma multimodal MRI dataset (UCSD-PTGBM)* (Version 3) [dataset]. The Cancer Imaging Archive. [doi:10.7937/fwv2-dt74](https://doi.org/10.7937/fwv2-dt74)

**Fiber Data Hub and DSI Studio**

Yeh, F.-C. (2025). [DSI Studio: an integrated tractography platform and fiber data hub for accelerating brain research](https://doi.org/10.1038/s41592-025-02762-8). *Nature Methods*, 22, 1617–1619.

We acknowledge ACCESS allocation **CIS200026** for the Fiber Data Hub derivatives.

**Related dataset publication**

Gagnon, L. et al. (2026). [The University of California San Diego Post-Treatment Glioblastoma (UCSD-PTGBM) annotated multimodal MRI Dataset](https://doi.org/10.1038/s41597-025-06499-z). *Scientific Data*, 13.
