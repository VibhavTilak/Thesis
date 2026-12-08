// Prerequisites:: Download all the citizen science images or any images for which you want to apply this macro.
// It allows the user to annotate on the image using any tool of the user's choice, then it simply creates a binary mask.
// The ROI is in white pixel (0,0,0) and background is in the black mask (255, 255, 255)

macro "Citizen Science - DORSAL Masks" {
    root = "/mnt/hdd/vishwa/vibhav/Geci/citizenscience/";
    patch = "DORSAL";

    setBatchMode(false);
    processFolder(root + "Palaghat_gap/", patch);
    processFolder(root + "Goa_gap/", patch);

    print("Finished processing " + patch + " masks in both gap folders.");
}

function processFolder(folder, patch) {
    if (!File.exists(folder)) {
        print("MISSING FOLDER: " + folder);
        return;
    }

    outputDir = folder + patch + "_MASKS/";
    File.makeDirectory(outputDir);

    names = getFileList(folder);
    Array.sort(names);

    for (i = 0; i < names.length; i++) {
        fileName = names[i];

        if (isImageFile(fileName)) {
            dot = lastIndexOf(fileName, ".");
            if (dot < 1) dot = lengthOf(fileName);
            baseName = substring(fileName, 0, dot);
            maskPath = outputDir + baseName + "_" + patch + "_MASK.png";

            // Resume support: keep masks already created. Delete a mask to redo it.
            if (File.exists(maskPath)) {
                print("ALREADY EXISTS - skipped: " + maskPath);
            } else {
                print("OPENING: " + folder + fileName);
                open(folder + fileName);
                imageTitle = getTitle();
                run("Select None");
                setTool("polygon");

                waitForUser(
                    "DORSAL MASK: " + fileName + "\n\n" +
                    "Trace ONLY the dorsal plumage area using the Freehand Selection tool.\n" +
                    "Exclude background, branches, legs and other non-plumage pixels.\n\n" +
                    "When the selection is complete, click OK to save the binary mask.\n" +
                    "Leave the selection empty to skip this image."
                );

                if (selectionType() == -1) {
                    print("SKIPPED - no selection: " + fileName);
                    close();
                } else {
                    run("Create Mask");
                    saveAs("PNG", maskPath);
                    close(); // closes the newly created mask
                    selectWindow(imageTitle);
                    close(); // closes the original RGB image
                    print("SAVED MASK: " + maskPath);
                }
            }
        }
    }
}

function isImageFile(fileName) {
    lowerName = toLowerCase(fileName);
    return endsWith(lowerName, ".jpg") ||
           endsWith(lowerName, ".jpeg") ||
           endsWith(lowerName, ".png") ||
           endsWith(lowerName, ".tif") ||
           endsWith(lowerName, ".tiff") ||
           endsWith(lowerName, ".bmp");
}
