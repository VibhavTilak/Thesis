// Extracts all the pixels from the museum image.
// Run the 01_ROI.ijm before this! as it would save your ROIs in the path /species_name/ROIs
// This automates the extraction technique. It splits the channels of an 8bit RGB image and extracts R, G, B 
// Also converts the RGB coordinates to the CIE Lab using the function which I have spceified later in this code.

requires("1.53");
setBatchMode(true);

// The patch name and exact filename suffix are filled separately in each macro.
PATCH_NAME = "VENTRAL";
PATCH_SUFFIX = "_ventral_standardized";

inputDir = getDirectory("Select folder containing standardized " + PATCH_NAME + " images");
if (inputDir == "") exit("No image folder selected.");
roiDir = getDirectory("Select folder containing matching " + PATCH_NAME + " .roi files");
if (roiDir == "") exit("No ROI folder selected.");
outputDir = getDirectory("Select output folder for " + PATCH_NAME + " full-pixel CSV");
if (outputDir == "") exit("No output folder selected.");

outputPath = outputDir + "full_pixel_" + PATCH_NAME + ".csv";
buildingPath = outputDir + "full_pixel_" + PATCH_NAME + ".building.csv";
backupPath = outputDir + "full_pixel_" + PATCH_NAME + ".previous.csv";
partDir = outputDir + "full_pixel_" + PATCH_NAME + "_parts/";
logPath = outputDir + "full_pixel_" + PATCH_NAME + "_extraction_log.csv";

header = "Image,Pixel,X,Y,R,G,B,ROI_pixels"; // patch is encoded in Image filename and output filename
logHeader = "Image,Status,ROI_file,Image_width,Image_height,ROI_pixels,Pixels_written,Part_file,Details\n";

if (!File.exists(inputDir)) exit("Museum image folder not found: " + inputDir);
if (!File.exists(roiDir)) exit("Existing ROI folder not found: " + roiDir);
if (!File.exists(partDir)) File.makeDirectory(partDir);

// Keep the new log cumulative across reruns.
if (File.exists(logPath)) {
    logText = File.openAsString(logPath);
    if (lengthOf(logText) == 0) logText = logHeader;
    if (!endsWith(logText, "\n")) logText = logText + "\n";
} else {
    logText = logHeader;
    File.saveString(logText, logPath);
}

files = getFileList(inputDir);
Array.sort(files);

imageCount = 0;
for (i = 0; i < files.length; i++) {
    name = files[i];
    lower = toLowerCase(name);
    isImage = endsWith(lower, ".jpg") || endsWith(lower, ".jpeg") ||
              endsWith(lower, ".png") || endsWith(lower, ".tif") ||
              endsWith(lower, ".tiff") || endsWith(lower, ".bmp");
    dotCount = lastIndexOf(name, ".");
    if (dotCount > 0) stemCount = substring(name, 0, dotCount);
    else stemCount = "";
    if (isImage && !File.isDirectory(inputDir + name) &&
        endsWith(toLowerCase(stemCount), toLowerCase(PATCH_SUFFIX))) imageCount++;
}

if (imageCount == 0) exit("No supported " + PATCH_NAME + " images ending in " + PATCH_SUFFIX + " were found in the selected folder.");

processedNow = 0;
alreadyComplete = 0;
skippedNoROI = 0;
skippedOther = 0;

print("Found " + imageCount + " matching " + PATCH_NAME + " image files (suffix: " + PATCH_SUFFIX + ").");
print("Checkpoint folder: " + partDir);
print("Extraction log: " + logPath);

for (i = 0; i < files.length; i++) {
    name = files[i];
    lower = toLowerCase(name);
    isImage = endsWith(lower, ".jpg") || endsWith(lower, ".jpeg") ||
              endsWith(lower, ".png") || endsWith(lower, ".tif") ||
              endsWith(lower, ".tiff") || endsWith(lower, ".bmp");

    if (!isImage || File.isDirectory(inputDir + name)) continue;

    dot = lastIndexOf(name, ".");
    if (dot < 1) continue;
    stem = substring(name, 0, dot);
    if (!endsWith(toLowerCase(stem), toLowerCase(PATCH_SUFFIX))) continue;
    imagePath = inputDir + name;
    roiPath = roiDir + stem + ".roi";
    partPath = partDir + stem + ".csv";
    tempPath = partDir + stem + ".partial.csv";
    donePath = partDir + stem + ".done.txt";

    if (!File.exists(roiPath)) {
        row = "" + csvQuote(name) + ",SKIPPED_NO_ROI,,NA,NA,NA,0,," + csvQuote("No matching .roi file") ;
        logText = appendLog(logText, logPath, row);
        skippedNoROI++;
        continue;
    }

    // A valid marker means the part was fully written during an earlier run.
    if (partIsComplete(partPath, donePath, imagePath, roiPath)) {
        markerText = File.openAsString(donePath);
        roiPixelsSaved = parseInt(markerValue(markerText, "ROI_PIXELS"));
        rowsSaved = parseInt(markerValue(markerText, "ROWS_WRITTEN"));
        row = "" + csvQuote(name) + ",ALREADY_COMPLETE," + csvQuote(roiPath) +
              ",NA,NA," + roiPixelsSaved + "," + rowsSaved + "," +
              csvQuote(partPath) + "," + csvQuote("Verified checkpoint; skipped re-extraction");
        logText = appendLog(logText, logPath, row);
        alreadyComplete++;
        print("Already complete: " + name + " (" + rowsSaved + " pixels)");
        continue;
    }

    // Remove stale/incomplete files for this image. They are never treated as complete.
    if (File.exists(donePath)) File.delete(donePath);
    if (File.exists(tempPath)) File.delete(tempPath);
    if (File.exists(partPath)) File.delete(partPath);

    row = "" + csvQuote(name) + ",IN_PROGRESS," + csvQuote(roiPath) +
          ",NA,NA,NA,0," + csvQuote(partPath) +
          "," + csvQuote("Extraction started; rerun will safely redo this image if interrupted");
    logText = appendLog(logText, logPath, row);

    open(imagePath);
    run("RGB Color");
    getDimensions(imgW, imgH, channels, slices, frames);
    depth = bitDepth();

    if (depth != 24) {
        row = "" + csvQuote(name) + ",SKIPPED_UNSUPPORTED," + csvQuote(roiPath) +
              "," + imgW + "," + imgH + ",NA,0," + csvQuote(partPath) +
              "," + csvQuote("Expected 24-bit RGB after RGB Color conversion; found bit depth " + depth);
        logText = appendLog(logText, logPath, row);
        skippedOther++;
        close();
        continue;
    }

    roiManager("reset");
    roiManager("open", roiPath);
    nRois = roiManager("count");

    if (nRois != 1) {
        row = "" + csvQuote(name) + ",SKIPPED_ROI_COUNT," + csvQuote(roiPath) +
              "," + imgW + "," + imgH + ",NA,0," + csvQuote(partPath) +
              "," + csvQuote("Expected exactly one ROI; found " + nRois);
        logText = appendLog(logText, logPath, row);
        skippedOther++;
        roiManager("reset");
        close();
        continue;
    }

    roiManager("select", 0);
    if (selectionType() == -1) {
        row = "" + csvQuote(name) + ",SKIPPED_INVALID_ROI," + csvQuote(roiPath) +
              "," + imgW + "," + imgH + ",NA,0," + csvQuote(partPath) +
              "," + csvQuote("ROI could not be selected");
        logText = appendLog(logText, logPath, row);
        skippedOther++;
        roiManager("reset");
        close();
        continue;
    }

    getSelectionBounds(rx, ry, rw, rh);
    if (rw < 1 || rh < 1 || rx < 0 || ry < 0 || rx + rw > imgW || ry + rh > imgH) {
        row = "" + csvQuote(name) + ",SKIPPED_INVALID_BOUNDS," + csvQuote(roiPath) +
              "," + imgW + "," + imgH + ",NA,0," + csvQuote(partPath) +
              "," + csvQuote("ROI bounds invalid or outside image");
        logText = appendLog(logText, logPath, row);
        skippedOther++;
        roiManager("reset");
        close();
        continue;
    }

    // Pass 1: count all pixels inside the ROI.
    roiPixels = 0;
    for (y = ry; y < ry + rh; y++) {
        for (x = rx; x < rx + rw; x++) {
            if (selectionContains(x, y)) roiPixels++;
        }
    }

    if (roiPixels < 1) {
        row = "" + csvQuote(name) + ",SKIPPED_EMPTY_ROI," + csvQuote(roiPath) +
              "," + imgW + "," + imgH + ",0,0," + csvQuote(partPath) +
              "," + csvQuote("ROI contains no image pixels");
        logText = appendLog(logText, logPath, row);
        skippedOther++;
        roiManager("reset");
        close();
        continue;
    }

    // Pass 2: write all ROI pixels to a temporary per-image CSV.
    // File.open() keeps one output handle open for this image. No File.append().
    partFile = File.open(tempPath);
    pixelNo = 0;
    buffer = "";
    chunkRows = 2000;

    for (y = ry; y < ry + rh; y++) {
        for (x = rx; x < rx + rw; x++) {
            if (selectionContains(x, y)) {
                packed = getPixel(x, y);
                red = (packed >> 16) & 0xff;
                green = (packed >> 8) & 0xff;
                blue = packed & 0xff;
                pixelNo++;

                line = "" + csvQuote(name) + "," + pixelNo + "," + x + "," + y +
                       "," + red + "," + green + "," + blue + "," + roiPixels;
                if (buffer == "") buffer = line;
                else buffer = buffer + "\n" + line;

                if (pixelNo % chunkRows == 0) {
                    print(partFile, buffer);
                    buffer = "";
                }
            }
        }
    }

    if (buffer != "") print(partFile, buffer);
    File.close(partFile);

    // Do not mark an image complete unless every ROI pixel was written.
    if (pixelNo != roiPixels || !File.exists(tempPath) || File.length(tempPath) <= 0) {
        row = "" + csvQuote(name) + ",FAILED_COUNT_CHECK," + csvQuote(roiPath) +
              "," + imgW + "," + imgH + "," + roiPixels + "," + pixelNo +
              "," + csvQuote(tempPath) + "," +
              csvQuote("Pixel count mismatch or empty temporary file; not marked complete");
        logText = appendLog(logText, logPath, row);
        skippedOther++;
        if (File.exists(tempPath)) File.delete(tempPath);
        roiManager("reset");
        close();
        continue;
    }

    // Promote the temporary file to a completed part only after closing it.
    if (File.exists(partPath)) File.delete(partPath);
    renamed = File.rename(tempPath, partPath);
    if (!renamed) {
        row = "" + csvQuote(name) + ",FAILED_PART_RENAME," + csvQuote(roiPath) +
              "," + imgW + "," + imgH + "," + roiPixels + "," + pixelNo +
              "," + csvQuote(tempPath) + "," +
              csvQuote("Could not rename temporary part; image will be retried on next run");
        logText = appendLog(logText, logPath, row);
        skippedOther++;
        roiManager("reset");
        close();
        continue;
    }

    partBytes = File.length(partPath);
    markerText = "IMAGE_MTIME=" + File.lastModified(imagePath) + "\n" +
                 "ROI_MTIME=" + File.lastModified(roiPath) + "\n" +
                 "ROI_PIXELS=" + roiPixels + "\n" +
                 "ROWS_WRITTEN=" + pixelNo + "\n" +
                 "PART_BYTES=" + partBytes + "\n";
    File.saveString(markerText, donePath);

    if (!partIsComplete(partPath, donePath, imagePath, roiPath)) {
        row = "" + csvQuote(name) + ",FAILED_CHECKPOINT," + csvQuote(roiPath) +
              "," + imgW + "," + imgH + "," + roiPixels + "," + pixelNo +
              "," + csvQuote(partPath) + "," +
              csvQuote("Part written but checkpoint verification failed");
        logText = appendLog(logText, logPath, row);
        skippedOther++;
        roiManager("reset");
        close();
        continue;
    }

    row = "" + csvQuote(name) + ",PROCESSED," + csvQuote(roiPath) +
          "," + imgW + "," + imgH + "," + roiPixels + "," + pixelNo +
          "," + csvQuote(partPath) + "," + csvQuote("All ROI pixels exported and checkpoint verified");
    logText = appendLog(logText, logPath, row);

    processedNow++;
    roiManager("reset");
    close();
    print("Processed " + (processedNow + alreadyComplete) + " complete images: " + name +
          " (" + pixelNo + " pixels)");
}

// Rebuild the VENTRAL master CSV from verified matching image parts only.
// The master is written to a new BUILDING file first; the old output is
// preserved as full_pixel.previous.csv before the new master is installed.
if (File.exists(buildingPath)) File.delete(buildingPath);
mergeFile = File.open(buildingPath);
print(mergeFile, header);

mergedImages = 0;
mergedRows = 0;

for (i = 0; i < files.length; i++) {
    name = files[i];
    lower = toLowerCase(name);
    isImage = endsWith(lower, ".jpg") || endsWith(lower, ".jpeg") ||
              endsWith(lower, ".png") || endsWith(lower, ".tif") ||
              endsWith(lower, ".tiff") || endsWith(lower, ".bmp");
    if (!isImage || File.isDirectory(inputDir + name)) continue;

    dot = lastIndexOf(name, ".");
    if (dot < 1) continue;
    stem = substring(name, 0, dot);
    if (!endsWith(toLowerCase(stem), toLowerCase(PATCH_SUFFIX))) continue;
    roiPath = roiDir + stem + ".roi";
    imagePath = inputDir + name;
    partPath = partDir + stem + ".csv";
    donePath = partDir + stem + ".done.txt";

    if (File.exists(roiPath) && partIsComplete(partPath, donePath, imagePath, roiPath)) {
        // Read one image part at a time, keeping memory use bounded by the
        // largest individual image part rather than the complete master CSV.
        partText = File.openAsString(partPath);
        if (partText != "") {
            if (endsWith(partText, "\n")) partText = substring(partText, 0, lengthOf(partText) - 1);
            if (endsWith(partText, "\r")) partText = substring(partText, 0, lengthOf(partText) - 1);
            print(mergeFile, partText);
            markerText = File.openAsString(donePath);
            mergedRows = mergedRows + parseInt(markerValue(markerText, "ROWS_WRITTEN"));
            mergedImages++;
        }
    }
}

File.close(mergeFile);

if (mergedImages == 0) {
    setBatchMode(false);
    exit("No verified image parts were available. Check the extraction log: " + logPath);
}

// Preserve the previous master file, then install the newly built one.
if (File.exists(outputPath)) {
    if (File.exists(backupPath)) File.delete(backupPath);
    movedOld = File.rename(outputPath, backupPath);
    if (!movedOld) {
        row = "" + csvQuote("__ALL__") + ",MERGE_PENDING,,,,,," + csvQuote(buildingPath) +
              "," + csvQuote("Could not move existing full_pixel.csv; verified parts and building CSV are preserved");
        logText = appendLog(logText, logPath, row);
        setBatchMode(false);
        showMessage("Extraction parts are safe; master merge is pending",
            "Completed image parts: " + mergedImages +
            "\nRows available: " + mergedRows +
            "\n\nCould not replace the existing full_pixel.csv, possibly because Windows has it locked.\n" +
            "Close any program using it and rerun this macro. Completed images will be skipped.\n\n" +
            "Building CSV: " + buildingPath +
            "\nParts: " + partDir +
            "\nLog: " + logPath);
        exit();
    }
}

installed = File.rename(buildingPath, outputPath);
if (!installed) {
    if (File.exists(backupPath)) File.rename(backupPath, outputPath);
    row = "" + csvQuote("__ALL__") + ",MERGE_FAILED,,,,,," + csvQuote(buildingPath) +
          "," + csvQuote("Could not install rebuilt master; verified image parts are preserved");
    logText = appendLog(logText, logPath, row);
    setBatchMode(false);
    showMessage("Image parts are safe; master installation failed",
        "Completed image parts: " + mergedImages +
        "\nRows available: " + mergedRows +
        "\n\nThe image parts are preserved. Rerun after checking file access.\n\n" +
        "Building CSV: " + buildingPath +
        "\nParts: " + partDir +
        "\nLog: " + logPath);
    exit();
}

row = "" + csvQuote("__ALL__") + ",MERGED,,,,," + mergedRows + "," +
      csvQuote(outputPath) + "," + csvQuote("Master CSV rebuilt from verified per-image parts");
logText = appendLog(logText, logPath, row);

setBatchMode(false);
showMessage(PATCH_NAME + " full-ROI pixel extraction and merge complete",
    "Image files found: " + imageCount +
    "\nNewly processed: " + processedNow +
    "\nAlready complete (resumed): " + alreadyComplete +
    "\nSkipped without ROI: " + skippedNoROI +
    "\nOther skips/failures: " + skippedOther +
    "\n\nImages included in master CSV: " + mergedImages +
    "\nTotal pixel rows: " + mergedRows +
    "\n\nMaster CSV:\n" + outputPath +
    "\n\nPer-image checkpoints:\n" + partDir +
    "\n\nProcessing log:\n" + logPath +
    "\n\nPrevious master (if one existed):\n" + backupPath);

function appendLog(oldText, path, row) {
    newText = oldText + row + "\n";
    File.saveString(newText, path);
    return newText;
}

function partIsComplete(partPath, donePath, imagePath, roiPath) {
    if (!File.exists(partPath) || !File.exists(donePath)) return 0;
    partBytesNow = File.length(partPath);
    if (partBytesNow <= 0) return 0;
    marker = File.openAsString(donePath);
    imageTime = File.lastModified(imagePath);
    roiTime = File.lastModified(roiPath);
    if (indexOf(marker, "IMAGE_MTIME=" + imageTime + "\n") < 0) return 0;
    if (indexOf(marker, "ROI_MTIME=" + roiTime + "\n") < 0) return 0;
    if (indexOf(marker, "PART_BYTES=" + partBytesNow + "\n") < 0) return 0;
    if (indexOf(marker, "ROWS_WRITTEN=") < 0) return 0;
    if (indexOf(marker, "ROI_PIXELS=") < 0) return 0;
    return 1;
}

function markerValue(markerText, key) {
    lines = split(markerText, "\n");
    prefix = key + "=";
    for (k = 0; k < lines.length; k++) {
        if (startsWith(lines[k], prefix)) return substring(lines[k], lengthOf(prefix));
    }
    return "0";
}

function csvQuote(s) {
    s = replace(s, "\"", "\"\"");
    return "\"" + s + "\"";
}
