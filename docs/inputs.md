# Preparing the fluorescence image

Use a grayscale neuropil landmark channel with visible glomerular interiors and dark interfaces. A sparse neuron channel cannot supply the same boundary evidence. Use one time point, nonnegative intensities and ZYX slice order. For multichannel TIFFs with a C axis, specify the one-based channel with `--channel 2` or extract the channel in Fiji. RGB images and time series need conversion first.

## Reference field

The original crop is 403 pixels wide, 189 high and 70 slices deep. Pixel spacing is approximately 0.519 × 0.519 × 1 µm. The two lobes appear side by side, with posterior tissue toward higher slice numbers. The fit uses the image-right field, zero-based X columns 185 through 384. Preserve the same anatomical framing, orientation and Z order. Register arbitrary whole-brain scans to a comparable template before cropping.

## FlyLight example

Use IS00127 to reproduce the [README preview](../README.md). This is the specimen used to build the atlas reference. The example checks the workflow on a known input. Use separate specimens to evaluate accuracy.

### Download the aligned brain

1. Create an `example` directory in the repository root. [Download the IS00127 H5J stack from FlyLight](https://flylight-raw.janelia.org/cgi-bin/downloader.cgi?id=8432251&product=aligned_jrc2018_unisex_hr_stack&db=raw&line=IS00127) and save it as `example/IS00127.h5j`. The macros use the filename to name their outputs.
2. To find the file manually or choose another line, open [FlyLight Raw](https://flylight-raw.janelia.org/cgi-bin/raw.cgi) and search by line, for example [IS00127](https://flylight-raw.janelia.org/cgi-bin/view_raw_imagery.cgi?line=IS00127). Find the adult **brain** image and choose **Download H5J stack: Aligned unisex**. The example uses record `8432251`, the JRC2018 unisex high-resolution stack. A projection or a ventral nerve cord image cannot substitute for this 3D brain stack.
3. Use [Fiji with the H5J loader](https://www.janelia.org/open-science/fly-light-split-gal4-driver-collection). The example has two channels. Channel 2 is the neuropil landmark. Verify the channels and alignment for any other line before using these macros.

### Prepare the TIFF in Fiji

Run each macro with **Plugins → Macros → Run**. Each processes all matching files in the folder you select, so keep the example in its own directory.

1. Run [extract_landmark_channel.ijm](../tools/extract_landmark_channel.ijm) and select `example/`. It extracts channel 2 and writes `example/landmark/IS00127_lm.tif`. Expect 1210 × 566 pixels and 174 slices.
2. Run [crop_landmark_glom.ijm](../tools/crop_landmark_glom.ijm) and select **`example/landmark/`**. It writes `example/landmark/landmark_glom/IS00127_lm_glom.tif`.
3. Open the cropped TIFF. Check for 403 × 189 pixels, 70 slices and two lobes side by side. Return to [Quick start](../README.md#quick-start) and run the IS00127 command.

For a manual crop of this exact acquisition, select channel 2 and Fiji slices 1–70. Use a rectangle with zero-based top-left coordinates X = 403 and Y = 168, width 403 and height 189. These coordinates are specific to this aligned field. For other layouts, match the anatomical framing before segmentation.

Image credit goes to the FlyLight Project Team, HHMI Janelia Research Campus. See [source attribution and reuse terms](../THIRD_PARTY_NOTICES.md#flylight-fluorescence).

## Other grids

The program resamples the entire supplied field to the reference grid and restores labels by nearest neighbor. Voxel size describes physical calibration. It cannot correct missing tissue or misplaced lobes. ImageJ micron calibration with Z spacing is read automatically. Otherwise supply `--voxel-size 0.519 0.519 1` with your actual X Y Z values. A matching uncalibrated grid defaults to reference spacing with a warning.

* Use `--side left` to mirror the image before processing and restore the original orientation on output. Run each side separately.
* Use `--mode cropped` for a single lobe occupying the equivalent of the full 200 × 189 × 70 registration field. Keep the original margins. A tightly cropped glomerulus is unsuitable.
* Left, cropped and resampled inputs are experimental. Validate them against manual annotations before quantitative use. Mirroring assumes comparable bilateral anatomy. Downsampling can disconnect small regions.

Only the first TIFF series is read. A plain page stack is treated as Z. Use a separate input folder for batch runs to avoid processing label files as fluorescence.
