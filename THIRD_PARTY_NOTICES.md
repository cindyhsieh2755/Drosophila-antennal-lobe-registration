# Data sources and modifications

The bundled reference uses [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
See [DATA_LICENSE.md](DATA_LICENSE.md) for the exact files covered.

## Hemibrain glomerular geometry

Credit Sri Jagannathan and Tomke Stuerner for creating the meshes, and the
Janelia FlyEM team for the underlying hemibrain connectome.

* Schlegel P et al. (2021). [Information flow, cell types and stereotypy in a full olfactory connectome](https://doi.org/10.7554/eLife.66018). eLife 10, e66018. [Supplementary file 12, PN-based meshes](https://cdn.elifesciences.org/articles/66018/elife-66018-supp12-v2.zip), © 2021 Schlegel et al., [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
* Scheffer LK et al. (2020). [A connectome and analysis of the adult Drosophila central brain](https://doi.org/10.7554/eLife.57443). eLife 9, e57443.
* Bates AS and Jefferis GSXE (2020). [hemibrainr](https://natverse.org/hemibrainr/), R package for the Janelia FlyEM hemibrain project. See the [mesh documentation](https://natverse.org/hemibrainr/reference/hemibrain_al.surf.html) and [original R data object](https://github.com/natverse/hemibrainr/blob/master/data/hemibrain_al.surf.rda).

The conversion used hemibrainr's hemibrain_al.surf. Redistribution of the
geometry relies on the independently published eLife supplement. All 58
named meshes matched the supplement at STL precision before anatomical
fitting, including all 325,702 triangles. The hemibrainr software is
GPL-3 and is not bundled. AL-segment supplies its own display colors.

AL-segment reoriented and scaled the geometry, applied a shared deformation
to fit IS00127, and stored vertices, indexed faces and names in NumPy format.

## FlyLight fluorescence

Credit the FlyLight Project Team at HHMI Janelia Research Campus for the
adult IS00127 image, record 8432251, aligned JRC2018 unisex high-resolution
stack from [FlyLight Raw](https://flylight-raw.janelia.org/).
The authors released the adult imagery under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

* Meissner GW et al. (2025). [A split-GAL4 driver line resource for Drosophila neuron types](https://doi.org/10.7554/eLife.98405.3). See the data availability statement and [FlyLight dataset record](https://doi.org/10.25378/janelia.21266625.v1).

AL-segment extracted the landmark channel, cropped the antennal lobes,
smoothed and sampled fluorescence at several scales, and incorporated
manual and automated annotations into the registration weights and
selection mask. The package includes derived features and sampled
intensities. It omits the original image stack.

The README figure shows five contrast-scaled sections of the same IS00127
landmark channel with automated outlines overlaid on the second row.
The figure is distributed under [CC BY 4.0](DATA_LICENSE.md).

These adaptations are by the AL-segment contributors (2026). No endorsement
by the source authors or their institutions is implied.
