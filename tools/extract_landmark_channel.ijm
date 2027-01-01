// Extract channel 2 from each H5J stack and save it as a TIFF stack.
input = getArgument();
if (input == "")
    input = getDirectory("Choose the raw images folder");
if (!endsWith(input, "/"))
    input = input + "/";
output = input + "landmark/";
File.makeDirectory(output);
if (!File.isDirectory(output))
    exit("Could not create " + output);

files = getFileList(input);
saved = 0;
existing = 0;
skipped = 0;
setBatchMode(true);
for (i = 0; i < files.length; i++) {
    name = files[i];
    if (!endsWith(toLowerCase(name), ".h5j"))
        continue;

    stem = substring(name, 0, lengthOf(name) - 4);
    target = output + stem + "_lm.tif";
    if (File.exists(target)) {
        existing++;
        continue;
    }

    showProgress(i, files.length);
    print("Opening " + name);
    open(input + name);
    source = getImageID();
    getDimensions(width, height, channels, slices, frames);
    if (channels != 2) {
        print("Skipped " + name + " (expected 2 channels, found " + channels + ")");
        close();
        skipped++;
        continue;
    }

    run("Duplicate...", "title=[" + stem + "_lm] duplicate channels=2 slices=1-" + slices + " frames=1-" + frames);
    getDimensions(outWidth, outHeight, outChannels, outSlices, outFrames);
    if (outChannels != 1 || outSlices != slices || outFrames != frames)
        exit("Unexpected dimensions after extracting channel 2 from " + name);

    // Publish the final name only after Fiji finishes saving the stack.
    temporary = output + stem + "_lm.partial.tif";
    saveAs("Tiff", temporary);
    close();
    selectImage(source);
    close();
    if (!File.rename(temporary, target))
        exit("Could not rename " + temporary + " to " + target);
    saved++;
}
setBatchMode(false);
showProgress(1);
print("Saved: " + saved + " | Already present: " + existing + " | Skipped: " + skipped);
