# From fluorescence to labels

1. To build the bundled reference, we fitted the atlas from the `hemibrainr` package to **55 target regions** in IS00127. These included 31 hand-drawn masks and 24 automated regions with posterior constraints. A shared affine transformation and smooth displacement field aligned the entire lobe, giving the hand-drawn masks three times the weight of the automated regions. The 55 regions guided the fit. Their numbers cannot be used as atlas IDs. The fitted atlas retains all **58 glomerular identities**, and the final segmentation uses all 58 labels for each lobe processed.
2. Registration optimizes a shared cubic B-spline deformation at three resolutions against fluorescence features. A sampled Jacobian check limits distortion. The transformed mesh supplies the starting geometry and surface centroids.
3. The algorithm uses the mesh and fluorescence to estimate each glomerulus’s territory. It adjusts V posteriorly along with VP5, VP1m, VP2, and VP3, then refines local boundaries. Use `--no-posterior` for a comparison without that correction.
4. Adaptive split and merge evaluates local boundary evidence and shape changes for up to three passes by default. A stable assignment stops early. A repeated state is flagged and the last distinct state retained. Set `--iterations` from 1 to 8 to adjust the limit.
5. Joint redistribution revisits neighboring territories to produce the final label map. A single integer per voxel enforces mutual exclusion. This approach expects the atlas identities to be present. It does not infer the number of glomeruli.

## Interpret the checks

Start with `preview.png`. Compare the fluorescence in the top row with the outlines below it. If the outlines miss the lobe or appear on the wrong side, check the input orientation, crop, and selected side before editing individual boundaries.

### Check overall alignment in `qc.json`

For `run` and `batch`, compare `correlation_before` and `correlation_after` under `registration`. A higher value after fitting means the fluorescence pattern in your image more closely matches the IS00127 reference. The program calculates Pearson correlation at selected points inside the reference mask after smoothing both images at 0.6 µm. The `refine` command starts from existing labels and skips registration.

**A correlation of 0.89 does not mean 89% segmentation accuracy.** Even a strong overall match can hide a misplaced boundary or a swapped identity.

### Check how much the labels changed

In `qc.json`, `changed_voxels_split_merge` lists how many voxel assignments differed in each proposed pass. Zero means that pass found no changes. A repeated proposal can be counted and then discarded. `changed_voxels_redistribution` counts the changes made by the final joint redistribution. Neither count measures anatomical accuracy.

### Use the `review` list to decide what to inspect first

| Entry in `qc.json` | What it means | What to check |
| --- | --- | --- |
| `low correlation` | The fitted correlation fell below 0.7 by default. The program still saves the result. | Check orientation, cropping, voxel spacing, and alignment across the full stack. |
| `split and merge repeated state` | A proposed segmentation repeated an earlier result. The program kept the last distinct result before joint redistribution. | Look for ambiguous boundaries between neighboring glomeruli. |
| `split and merge pass limit` | Labels were still changing on the last allowed pass. | Inspect neighboring territories for incorrect splits or joins. |
| A glomerulus name | The label has disconnected pieces, or its interior is no brighter than its boundary, or the contrast could not be measured. | Find the corresponding row in `centroids_*.csv` and inspect that region in Fiji. |

Use `--min-correlation` to change the warning threshold. Changing it does not improve the fit.

### Check individual glomeruli in `centroids_*.csv`

- **`boundary` and `core`** give the mean raw fluorescence in the outermost layer of the label and the remaining interior. A voxel belongs to the boundary if any of its six face neighbors lies outside the label.
- **`contrast`** equals `core` minus `boundary`. A positive value is consistent with a brighter interior and darker edges. If the value is zero, negative, or missing, check whether the outline cuts through bright tissue or the label is too thin to have an interior.
- **`components`** counts connected pieces in 3D. A value above 1 warrants a check for stray fragments or gaps between slices.
- **`volume_um3`** depends on voxel spacing. Verify the spacing before comparing volumes across specimens.

### Verify the result in Fiji

Open the filled `labels_*.tif` and matching fluorescence stack in the [Glomerulus Editor](../README.md#visualize-and-correct-the-segmentation-in-fiji). Use the CSV’s `slice` directly in Fiji and locate `marker_x`, `marker_y` on that slice. The marker lies inside the label, as close as possible to its geometric center. The separate `x`, `y`, and `z` columns give the zero-based centroid coordinates.

Follow each flagged region through adjacent slices and check whether its outline follows the darker gaps between glomeruli. Inspect the posterior and medial regions carefully. Even if the review list is empty, verify the remaining identities and boundaries before quantitative analysis. Use **Save revision** to keep corrections separate from the automated result.
