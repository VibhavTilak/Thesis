// This allows you to draw an ROI and saves the ROI automatically so you dont have to waste 
// The precious time!
// Run these macros in the ImageJ .. Run -> New -> Macros 
// These macros are written and optimized for linux systems for ImageJ verion 1.53!
// Please feel free to debug for Fiji (ImageJ) or newer versions in the future. 

requires("1.53");

inputDir = "/mnt/hdd/vishwa/vibhav/Duat";
roiDir = inputDir + "ROIs/";
logPath = roiDir + "ROI_annotation_log.csv";

if (!File.exists(inputDir))
    exit("Input folder not found:\n" + inputDir);

if (!File.exists(roiDir))
    File.makeDirectory(roiDir);

files = getFileList(inputDir);
Array.sort(files);

// Count supported images first.
imageCount = 0;
for (i = 0; i < files.length; i++) {
    name = files[i];
    lower = toLowerCase(name);
    isImage = endsWith(lower, ".jpg") || endsWith(lower, ".jpeg") ||
              endsWith(lower, ".png") || endsWith(lower, ".tif") ||
              endsWith(lower, ".tiff") || endsWith(lower, ".bmp");
    if (isImage && !File.isDirectory(inputDir + name)) imageCount++;
}

if (imageCount == 0)
    exit("No supported images found in:\n" + inputDir);

savedCount = 0;
skippedCount = 0;
keptExistingCount = 0;
failedCount = 0;
openedCount = 0;
stopMacro = 0;

logText = "Image,Action,ROI_File,Details\n";

print("Found " + imageCount + " images.");
print("ROIs will be saved in: " + roiDir);

for (i = 0; i < files.length; i++) {
    if (stopMacro) break;

    name = files[i];
    lower = toLowerCase(name);
    isImage = endsWith(lower, ".jpg") || endsWith(lower, ".jpeg") ||
              endsWith(lower, ".png") || endsWith(lower, ".tif") ||
              endsWith(lower, ".tiff") || endsWith(lower, ".bmp");

    if (!isImage || File.isDirectory(inputDir + name)) continue;

    // Preserve the complete image stem, removing only the final extension.
    dot = lastIndexOf(name, ".");
    if (dot < 1) continue;
    stem = substring(name, 0, dot);

    imagePath = inputDir + name;
    roiPath = roiDir + stem + ".roi";

    // Do not leave a selection from the previous image active.
    open(imagePath);
    openedCount++;
    run("Select None");

    imageFinished = 0;

    while (!imageFinished && !stopMacro) {
        waitForUser(
            "Draw ROI: " + name,
            "Image " + openedCount + " of " + imageCount + "\n\n" +
            "Draw one ROI around the specimen / body region.\n" +
            "When finished, click OK in this message.\n\n" +
            "To skip this image, click OK without drawing an ROI,\n" +
            "then choose 'Skip image' in the next dialog."
        );

        Dialog.create("Choose action");
        Dialog.addMessage("Current image:\n" + name);
        Dialog.addMessage("Expected ROI filename:\n" + stem + ".roi");
        Dialog.addChoice(
            "Action",
            newArray("Save ROI and continue", "Skip image", "Stop macro"),
            "Save ROI and continue"
        );
        Dialog.show();
        action = Dialog.getChoice();

        if (action == "Skip image") {
            skippedCount++;
            logText = logText + csvQuote(name) + ",SKIPPED,," + csvQuote("Skipped by user") + "\n";
            print("Skipped: " + name);
            imageFinished = 1;

        } else if (action == "Stop macro") {
            logText = logText + csvQuote(name) + ",STOPPED,," + csvQuote("Macro stopped by user") + "\n";
            stopMacro = 1;
            imageFinished = 1;

        } else if (action == "Save ROI and continue") {
            if (selectionType() == -1) {
                showMessage(
                    "No ROI selected",
                    "No ROI is currently selected for:\n" + name +
                    "\n\nDraw an ROI on the image, then try Save again.\n" +
                    "Or choose Skip image."
                );
            } else {
                // Protect an existing ROI from accidental replacement.
                overwriteChoice = "Overwrite existing ROI";
                if (File.exists(roiPath)) {
                    Dialog.create("ROI already exists");
                    Dialog.addMessage("An ROI already exists for:\n" + stem + ".roi");
                    Dialog.addChoice(
                        "Choose action",
                        newArray("Overwrite existing ROI", "Keep existing and skip", "Stop macro"),
                        "Keep existing and skip"
                    );
                    Dialog.show();
                    overwriteChoice = Dialog.getChoice();
                }

                if (overwriteChoice == "Keep existing and skip") {
                    keptExistingCount++;
                    logText = logText + csvQuote(name) + ",KEPT_EXISTING," + csvQuote(roiPath) + "," +
                               csvQuote("Existing ROI was not overwritten") + "\n";
                    print("Kept existing ROI: " + roiPath);
                    imageFinished = 1;

                } else if (overwriteChoice == "Stop macro") {
                    logText = logText + csvQuote(name) + ",STOPPED,," + csvQuote("Stopped at existing ROI prompt") + "\n";
                    stopMacro = 1;
                    imageFinished = 1;

                } else {
                    if (File.exists(roiPath)) File.delete(roiPath);
                    saveAs("selection", roiPath);

                    if (File.exists(roiPath) && File.length(roiPath) > 0) {
                        savedCount++;
                        logText = logText + csvQuote(name) + ",SAVED," + csvQuote(roiPath) + "," +
                                   csvQuote("ROI saved successfully") + "\n";
                        print("Saved ROI: " + roiPath);
                        imageFinished = 1;
                    } else {
                        failedCount++;
                        showMessage(
                            "ROI save could not be verified",
                            "ImageJ did not create the expected ROI file:\n" + roiPath +
                            "\n\nThe image will remain open so you can try again or skip it."
                        );
                    }
                }
            }
        }
    }

    // Close this source image without saving changes to it.
    if (isOpen(name)) {
        selectWindow(name);
        run("Select None");
        close();
    }

    // Persist the log after every image, so progress survives interruption.
    File.saveString(logText, logPath);
}

File.saveString(logText, logPath);

if (stopMacro) {
    showMessage(
        "ROI annotation stopped",
        "The macro was stopped by the user.\n\n" +
        "Images opened: " + openedCount + "\n" +
        "ROIs saved: " + savedCount + "\n" +
        "Images skipped: " + skippedCount + "\n" +
        "Existing ROIs kept: " + keptExistingCount + "\n" +
        "Save attempts not verified: " + failedCount + "\n\n" +
        "ROI folder:\n" + roiDir + "\n\nLog:\n" + logPath
    );
} else {
    showMessage(
        "ROI annotation complete",
        "Images found: " + imageCount + "\n" +
        "Images opened: " + openedCount + "\n" +
        "ROIs saved: " + savedCount + "\n" +
        "Images skipped: " + skippedCount + "\n" +
        "Existing ROIs kept: " + keptExistingCount + "\n" +
        "Save attempts not verified: " + failedCount + "\n\n" +
        "ROI folder:\n" + roiDir + "\n\nLog:\n" + logPath
    );
}

function csvQuote(s) {
    s = replace(s, "\"", "\"\"");
    return "\"" + s + "\"";
}
