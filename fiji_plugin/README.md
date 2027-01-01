# Glomerulus Editor for Fiji

Edit a single 3D label map while viewing fluorescence. Each pixel has one ID, so transferring it to one region updates the other region immediately. The brush acts on one Z slice at a time. Interpolate Missing Slices fills a selected internal gap across multiple slices.

## Install

Copy Glomerulus_Editor.jar to the plugins directory of Fiji. Keep only one copy there. Restart Fiji and open **Plugins → Fly Brain → Glomerulus Editor**. The JAR targets Java 11 or later. Tested with ImageJ 1.54p in Fiji on macOS with Java 21.

## Inputs and pairing

1. Choose a **filled 8-bit label TIFF stack**. A shell-only mask or an ROI ZIP is not suitable. Zero means background. IDs 1–255 identify regions. At least one nonzero ID is required.
2. Browse to the raw grayscale fluorescence TIFF in the pairing dialog. The files may have unrelated names and live in separate folders. Both must have one channel, one time point, equal width, height and slice count, and at least two slices. They must already be registered. Verify specimen, orientation, scale and slice order yourself. Equal dimensions do not prove correspondence.
3. Leave the atlas box unchecked for numeric labels. The menu lists nonzero IDs present in the mask. Only enable the 58-name HemibrainR option for the specific ID mapping in Glomerulus_Editor.java. It is preselected if a neighboring centroids_ID.csv has the matching header and all 58 ordered ID/name pairs. No CSV is required.

For masks named labels_03985.tif, the plugin searches the mask folder and each ancestor for raw images/landmark_glom/IS03985_lm_glom.tif. Any length of numeric ID works. The nearest match is an editable suggestion. The plugin does not upload data or scan other directories recursively.

## Synchronized fluorescence reference

The editor opens a separate read-only reference window. It displays the same fluorescence and just the orange outline of the current target, without other glomeruli or ROI names. The title identifies the sample, target and Fiji slice. If the target is absent, the window shows fluorescence alone.

* Zoom and pan in the editing window. The reference follows its visible image region and fits it to the reference window. You can move or resize the reference independently. Scroll over either image to change Z.
* Change the target in the controls to switch the reference outline. Brush edits appear while dragging. Undo, redo and applied gap interpolations update the outline too.
* Clear **Reference outline** to inspect fluorescence alone. This is independent of **Show outlines** in the editor.
* Close or hide the reference and select **Reference window** to bring it back. Closing the editor closes both views.

## Edit

* Use Navigate / zoom and the Fiji Z slider to position the view. Select the orange target. Go to target jumps to the slice with its largest area.
* **Grow target** expands into empty background and the selected cyan neighbor while protecting other named labels. Select Background to grow into empty pixels only. Automatic lets the target take any brushed pixel. The brush also works on an empty slice and can create disconnected patches.
* **Shrink target** returns brushed target pixels to background, regardless of which neighbor is selected. This can create an intentional gap. Start at the outer edge and brush inward to trim it.
* **Give to neighbor** transfers brushed target pixels to the selected neighbor. Use this mode to shrink the target while expanding a neighboring region without leaving a gap. Automatic distributes pixels to touching nonzero neighbors along four-connected paths in the stroke. It leaves the target unchanged if no neighbor touches the stroke.
* Outlines redraw during each drag. Release to finish one undoable stroke. Radius zero edits individual pixels. Hold Shift before starting a stroke to reverse Grow and Give. Shift with Shrink restores only background pixels to the target. Undo restores the exact prior labels.
* Use the editor's Undo and Redo for the last 100 changes. The overlay is a preview. Use the editor brush and Save revision, not Fiji drawing tools or ROI Manager edits.

## Interpolate Missing Slices

1. Select the target, then choose a neighbor if you want to limit transfers. For example, select V and VP5. Scroll to a missing slice or choose any detected gap in the next dialog.
2. Click **Interpolate Missing Slices**. Each menu entry lists the missing Fiji slices and the two labeled anchor slices. A target pixel anywhere on the slice counts as present. Partially drawn slices and missing ends of a stack are not interpolated. For missing ends, paint an anchor first.
3. Choose which pixels can change. **Background only** protects every nonzero ID. The named option permits background and the chosen neighbor. **Automatic** permits every ID inside the proposed area, so check the transfer counts carefully. Protected labels can clip or split the target. If a slice is completely blocked, nothing is applied.
4. Leave **Refine using fluorescence** on for bright interiors with dark edges. Click OK to preview. Scrub the slider to check every proposed slice. Toggle the outlines to compare with fluorescence. Orange shows the target and cyan shows remaining neighbors. Counts cover the entire proposed gap. To compare with geometry alone, cancel and reopen with refinement off.
5. **Apply gap** changes all proposed slices together. The original anchors and all other slices stay fixed. Undo or Redo treats the gap as one edit. Use Save revision to write the result.

The plugin aligns the two anchor shapes by centroid and linearly blends their signed distance maps along Z. It assumes uniformly spaced slices. Refinement searches up to three XY pixels along local boundary normals, favoring dark edges with brighter tissue just inside. It smooths the displacements and limits departures from the interpolated shape. Weak boundaries, long gaps, and large changes in shape warrant extra inspection. Add a manual intermediate anchor to split a difficult gap. A single label per voxel prevents overlaps but does not guarantee anatomical accuracy or connectivity.

## Save and reopen

**Save revision** keeps automatic numbering. It creates manual_001, manual_002, and so on next to the input mask. Reopening an output from a manual_NNN directory saves subsequent revisions alongside that directory. The destination must be writable. For a mask named labels_03985.tif the revision contains these files.

* labels_03985.tif contains the updated 3D label IDs. Select this file to resume editing.
* surfaces_03985.zip contains named filled area ROIs indexed by Fiji slice.
* centroids_03985.csv contains voxel counts and mean XYZ coordinates in zero-based voxels. Fiji_slice is one-based. Absent regions have count zero.

**Save As…** lets you pick an existing writable output directory, a new revision folder name and the shared filename identifier. Use Browse to select the directory. Enter the identifier without a file extension and check the live preview before saving. For example, revision folder `manual_Cindy_v01` and identifier `03985_corrected` produce:

```
manual_Cindy_v01/
  labels_03985_corrected.tif
  surfaces_03985_corrected.zip
  centroids_03985_corrected.csv
```

Existing revision folders are never replaced. Cancel keeps unsaved edits in memory. Save As applies to that export only. Subsequent automatic saves still use the initially opened mask and the original numbering location. Reopen the exported TIFF to continue from that copy. If you use a custom identifier or output path, you may need to select the matching fluorescence TIFF manually.

For automatic saves, other filenames use the mask stem after stripping an optional labels_ prefix. Numeric mode redetects present IDs when reopening. Check for accidental deletions and disconnected regions. The editor prevents overlapping labels but does not enforce connectivity or anatomical accuracy.

## Build from source

Use JDK 11 or newer with javac and jar on PATH. Replace the example ImageJ JAR path with the actual ij-1.*.jar in the local Fiji jars folder. No project data is required.

On macOS or Linux, run `sh build.sh "/path/to/Fiji/jars/ij-1.54p.jar"`. On Windows or other platforms, run the following in the source directory.

```
mkdir classes
javac -encoding UTF-8 --release 11 -classpath "path/to/ij-1.54p.jar" -d classes Glomerulus_Editor.java
jar cf Glomerulus_Editor.jar plugins.config -C classes .
```

The optional test creates temporary synthetic TIFFs. Use a semicolon as the classpath separator on Windows.

```
javac -cp "path/to/ij-1.54p.jar:Glomerulus_Editor.jar" PortableTest.java GapTest.java SaveAsTest.java
java -ea -Djava.awt.headless=true -cp "path/to/ij-1.54p.jar:Glomerulus_Editor.jar:." PortableTest
java -ea -Djava.awt.headless=true -cp "path/to/ij-1.54p.jar:Glomerulus_Editor.jar:." GapTest
java -ea -Djava.awt.headless=true -cp "path/to/ij-1.54p.jar:Glomerulus_Editor.jar:." SaveAsTest
```


## Live brush test

On a graphical desktop with a JDK, run the following to open a temporary synthetic stack, check rendered boundaries before mouse release, and test background growth, shrinkage, neighboring labels and undo. Use semicolons as classpath separators on Windows.

```
javac -cp "path/to/ij-1.54p.jar:Glomerulus_Editor.jar" LiveBrushTest.java ReferenceTest.java
java -ea -cp "path/to/ij-1.54p.jar:Glomerulus_Editor.jar:." LiveBrushTest
java -ea -cp "path/to/ij-1.54p.jar:Glomerulus_Editor.jar:." ReferenceTest
```
