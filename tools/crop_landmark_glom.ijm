// Crop the central third, shifted 20 pixels upward, and keep the first 70 Z slices.
input = getDirectory("Select aligned landmark TIFFs");
output = input + "landmark_glom/";
if (!File.isDirectory(input))
    exit("Input folder does not exist: " + input);
File.makeDirectory(output);
if (!File.isDirectory(output))
    exit("Could not create output folder: " + output);

files = getFileList(input);
saved = 0;
skipped = 0;
setBatchMode(true);
for (i = 0; i < files.length; i++) {
    name = files[i];
    lower = toLowerCase(name);
    if (!endsWith(lower, ".tif") && !endsWith(lower, ".tiff"))
        continue;

    stem = substring(name, 0, lastIndexOf(name, "."));
    target = output + stem + "_glom.tif";
    if (File.exists(target) || File.exists(output + stem + "_glom.partial.tif")) { skipped++; continue; }

    showProgress(i, files.length);
    print("Opening " + name);
    open(input + name);
    source = getImageID();
    getDimensions(width, height, channels, slices, frames);
    if (channels != 1 || frames != 1 || slices < 70) {
        print("Skipped " + name + ": expected one channel, one time point and at least 70 Z slices.");
        close();
        skipped++;
        continue;
    }

    // Round to whole pixels, then move the centered rectangle upward by 20 pixels.
    cropWidth = round(width / 3);
    cropHeight = round(height / 3);
    x = floor((width - cropWidth) / 2);
    y = maxOf(0, floor((height - cropHeight) / 2) - 20);
    makeRectangle(x, y, cropWidth, cropHeight);
    run("Duplicate...", "title=[" + stem + "_glom] duplicate range=1-70");
    getDimensions(outWidth, outHeight, outChannels, outSlices, outFrames);
    if (outWidth != cropWidth || outHeight != cropHeight || outChannels != 1 || outSlices != 70 || outFrames != 1)
        exit("Unexpected cropped dimensions for " + name);

    // Write a temporary TIFF, then publish the final name after saving.
    temporary = output + stem + "_glom.partial.tif";
    saveAs("Tiff", temporary);
    close();
    selectImage(source);
    close();
    if (!File.rename(temporary, target))
        exit("Could not rename " + temporary + " to " + target);
    saved++;
    print("Saved " + stem + "_glom.tif: " + cropWidth + " x " + cropHeight + " x 70");
}
setBatchMode(false);
showProgress(1);
print("Saved: " + saved + " | Skipped: " + skipped);
