# AL-segment

AL-segment fits a glomerular atlas to a 3D fluorescence image of the *Drosophila* antennal lobes. It produces **58 named, non-overlapping labels for one lobe**. Review the boundaries and correct them in Fiji with the [Glomerulus Editor](fiji_plugin/README.md).

![Five fluorescence sections above the same sections with colored glomerular boundaries on the image-right lobe](docs/images/segmentation_example.png)

*IS00127, Fiji slices 23, 31, 39, 46 and 54. The top row shows fluorescence. The bottom row shows the automated segmentation. This specimen was used to build the reference. Image adapted from the FlyLight Project Team, HHMI Janelia Research Campus. [Sources and attribution](THIRD_PARTY_NOTICES.md) · [CC BY 4.0](DATA_LICENSE.md).*

## Is my image suitable?

**Start with an aligned antennal-lobe crop.** Register whole-brain scans to a comparable template before cropping. The program fits the atlas within the supplied field of view. It cannot locate the lobes in an arbitrary scan.

- Use a grayscale neuropil landmark TIFF with visible glomeruli and darker gaps between them. For multichannel stacks, select the landmark channel with `--channel` (one-based).
- Match the framing above, with the two lobes side by side and posterior tissue toward higher slice numbers. The default target is the **right side of the image**.
- The reference is 403 × 189 × 70 voxels at approximately 0.519 × 0.519 × 1 µm (X, Y, Z). For other grids, check the [input preparation guide](docs/inputs.md) before running. Resampling cannot correct a different orientation or missing tissue.

For a first run, follow the [FlyLight example](docs/inputs.md#flylight-example) to download IS00127 and prepare the TIFF shown above.

## Install

Use Python 3.10 or later with a compatible PyTorch build. CPU execution is sufficient. The fitted reference is bundled, so segmentation runs offline after installation. Fiji is optional for segmentation.

Clone the repository or download and extract its ZIP. For a clone, run

```sh
git clone https://github.com/cindyhsieh2755/Drosophila-antennal-lobe-registration.git
cd Drosophila-antennal-lobe-registration
```

Open a terminal in the repository root. Choose the commands for your system and keep the environment active for the rest of the session.

**macOS or Linux**

```sh
python3 -m venv .venv
source .venv/bin/activate
```

**Windows PowerShell**

```powershell
py -m venv .venv
.\.venv\Scripts\Activate.ps1
```

**All platforms**

```sh
python -m pip install .
al-segment --version
al-segment check-reference
```

If your TIFF compression requires a codec, install it with `python -m pip install imagecodecs`.

## Quick start

For your own data, replace `brain.tif` with your prepared TIFF. Use a new output folder for each run.

```sh
al-segment run --input brain.tif --output outputs/brain
```

The command runs all refinement steps automatically. Open `labels_brain.tif` in Fiji for the final segmentation.

To reproduce the README figure, prepare [IS00127 from FlyLight](docs/inputs.md#flylight-example) first. From the repository root, run

```sh
al-segment run --input example/landmark/landmark_glom/IS00127_lm_glom.tif --voxel-size 0.518916 0.518916 1 --output outputs/IS00127
```

Compare `outputs/IS00127/preview.png` with the figure above. Open `labels_IS00127_lm_glom.tif` with the prepared grayscale TIFF for [review in Fiji](#visualize-and-correct-the-segmentation-in-fiji).

## Output files

Start with `preview.png` and `qc.json`. The upper row shows fluorescence and the lower row shows boundaries at the same five slices. Inspect the full stack before accepting identities.

| File | Use |
| --- | --- |
| README.txt | [Fiji review and correction instructions](#visualize-and-correct-the-segmentation-in-fiji) for this brain |
| preview.png | Fluorescence and outlines at five matching slices |
| labels_brain.tif | Filled 8-bit Fiji label stack. Background is 0. See the [ID and color table](src/al_segment/atlas/glomeruli.csv). |
| surfaces_brain.tif | Inner boundary voxels carrying the same IDs |
| centroids_brain.csv | Zero-based XYZ centers, one-based Fiji marker slice, volume and contrast |
| qc.json | Registration scores, changed voxel counts, settings and review flags |
| warp.npz | Optional registration parameters for `run` and `batch` with `--save-warp` |

For editable surface and point ZIPs, add `--fiji "/path/to/Fiji"` pointing to the directory containing `jars/ij-1*.jar`. A JDK 11+ is required in Fiji's java directory or on PATH. Open the source stack in Fiji and load one ZIP through ROI Manager → More → Open. For joint boundary edits, open the **filled labels** in the plugin and choose the matching single-channel image.

## Visualize and correct the segmentation in Fiji

Each new result from `run`, `refine` or `batch` includes a `README.txt` with the filenames and review flags for that brain. Keep the original fluorescence TIFF available. The plugin works with the default output, without `--fiji` or ROI ZIPs.

### Open the matching pair

1. Copy [Glomerulus_Editor.jar](fiji_plugin/Glomerulus_Editor.jar) into Fiji’s `plugins` directory. Keep one copy and restart Fiji.
2. Choose **Plugins → Fly Brain → Glomerulus Editor**. Open **`labels_brain.tif`**, the filled 8-bit label stack. The surface TIFF contains only edges and cannot be edited as a filled mask.
3. In **Raw fluorescence TIFF**, select the original `brain.tif`. For multichannel input, use Fiji’s **Image → Color → Split Channels**, then save the channel used for segmentation as a separate grayscale TIFF. Check the specimen, width, height, slice count, orientation and Z order. Both stacks must have one channel and one time point.
4. Confirm **Use the 58 HemibrainR glomerulus names** for AL-segment outputs. Keep `centroids_brain.csv` beside the label TIFF so the editor can recognize the mapping.

### Inspect the full stack

Stay in **Navigate / zoom** while inspecting. Turn on **Show outlines** and **Show names**. Choose a **Target** (orange) and click **Go to target** to jump to its largest cross-section. A selected **Neighbor** appears in cyan.

Scroll through Z in either window. The synchronized **Reference window** shows only the target outline. Clear **Reference outline** to see the fluorescence alone. Check that borders follow darker interfaces and that each label stays continuous across slices. Look for missing sections, incorrect splits or joins and extensions beyond the lobe. Check the posterior and medial regions even if `qc.json` has no warnings.

### Correct and save

Use the editor brush to change labels one slice at a time. Choose the neighbor before painting. **Automatic** can affect multiple labels.

| Control | Effect |
| --- | --- |
| **Grow target** | Expand into background or the selected neighbor. Choose **Background** to protect all other labels. |
| **Shrink target** | Return brushed target pixels to background. |
| **Give to neighbor** | Transfer target pixels to a neighbor without leaving a gap. |
| **Interpolate Missing Slices** | Fill an internal gap between labeled slices. Preview the proposal and check which labels would lose pixels before applying it. |
| **Undo** / **Redo** | Revisit edits and check the updated outlines. |

Click **Save revision** to create a new folder such as `manual_001/` beside the original labels. It contains the corrected label TIFF, surface ROI ZIP and centroid CSV. Use **Save As…** to customize the destination and names. Reopen the **revised label TIFF** to continue editing. The revised CSV contains IDs, names, centroid coordinates, a Fiji slice and voxel counts. It omits the automated contrast and volume measurements. The original preview and QC report still describe the automated result.

See the [editor guide](fiji_plugin/README.md) for brush shortcuts, interpolation options and saving details.

## Other workflows

```sh
al-segment batch --input stacks --output outputs/cohort
al-segment refine --input brain.tif --labels existing_labels.tif --output outputs/refined
al-segment run --help
```

Batch processes TIFFs directly inside the input folder in filename order. Each stem gets a separate folder. Existing results are protected. Failures are reported and return a nonzero status after the remaining files run.

Use `refine` only if you already have a filled label TIFF on the same grid as the fluorescence image with all 58 IDs in atlas order. It skips registration and runs split and merge followed by joint redistribution. It can change any region, including manually edited ones.

See [methods and checks](docs/methods.md), [the Python example](examples/segment.py), [tests](tests/) and [sources and usage notes](THIRD_PARTY_NOTICES.md).

## Validation and limitations

**Tested environment.** Installation, all eight local tests and CPU segmentation were verified on macOS with Python 3.14.10. Windows and Linux have not been independently tested.

The atlas assumes all 58 identities are present. The program can assign a plausible outline to the wrong glomerulus, especially where neighboring structures have weak boundaries. Registration correlation measures fluorescence alignment. It cannot establish anatomical accuracy.

Independent segmentation accuracy across specimens has yet to be established. Check each stack in Fiji, including the posterior and medial regions, and compare representative samples with manual annotations before quantitative use. Treat mirrored left lobes, single-lobe crops and resampled grids as experimental.

## AI-assisted development

This project was created with substantial assistance from OpenAI Codex in algorithm design, Python and Java implementation, testing and documentation. The researcher set the biological objectives, supplied annotations and guided revisions through visual inspection.

Segmentation runs locally without a generative AI service. Check results against your own fluorescence images before quantitative use. See the [AI disclosure](AI_DISCLOSURE.md) for contributions, verification and limitations.

## License and citation

The original Python and Fiji software is available under the [MIT License](LICENSE).
The bundled reference and label table are covered by [CC BY 4.0](DATA_LICENSE.md).
Please cite [AL-segment](CITATION.cff) and credit the [source authors and datasets](THIRD_PARTY_NOTICES.md)
when using the reference. The 58 colors are generated by AL-segment. Match
regions across versions by their numeric IDs or glomerulus names.
