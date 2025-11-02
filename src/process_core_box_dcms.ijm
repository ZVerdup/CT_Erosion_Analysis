// =====================================================================
//  Combined Macro (Option 1: Safe Temp-folder DICOM filter)
// =====================================================================
//  Version: 2025-10-28  (for ImageJ 1.54q)
//  Steps:
//   1. Copy only .dcm files into a temporary folder
//   2. Import sorted DICOM sequence from that folder
//   3. Convert → Blur → Otsu Threshold → Binary Mask
//   4. Detect top & bottom valid slices
//   5. Compute per-slice depth, area, and erosion index
//   6. Override erosion index for first/last n valid slices
//   7. Save CSV summary → Quit ImageJ
// =====================================================================

requires("1.54q");

// ---------------------- USER SETTINGS ----------------------
sigma = 1.5;                        // Gaussian blur sigma
pixelsPerInch = 71.5322;
coreDiameter_in = 4.0;
emptyAreaPxThreshold = 130000;
emptyFracThreshold = 0.99;
coreIsWhite = true;
dec = 6;

// Edge slice override
nEdgeSlices = 5;
edgeErosionValue = 0.25;

// Depth spacing
voxelZ_mm = 1.0;
voxelZ_ft = voxelZ_mm * 0.00328084;

// ---------------------- ARGUMENT PARSING ----------------------
arg = getArgument();
args = split(arg, ",");
if (lengthOf(args) < 2) {
    print("⚠️  Missing arguments. Usage: folder,baseDepth_ft");
    exit();
}

inputDir = args[0];
baseDepth_ft = parseFloat(args[1]);

print("===================================================");
print("Processing folder: " + inputDir);
print("Base depth (ft): " + baseDepth_ft);
print("===================================================");

// ---------------------- COPY ONLY DICOM FILES (SAFE) ----------------------
if (!endsWith(inputDir, File.separator))
    inputDir = inputDir + File.separator;

tmpDir = getDirectory("temp") + "DICOM_temp/";
File.makeDirectory(tmpDir);
print("Temporary import folder: " + tmpDir);

allFiles = getFileList(inputDir);
copiedCount = 0;

for (f = 0; f < allFiles.length; f++) {
    name = toLowerCase(allFiles[f]);

    // Skip subfolders
    if (File.isDirectory(inputDir + allFiles[f]))
        continue;

    // Copy only .dcm files (case-insensitive)
    if (endsWith(name, ".dcm")) {
        fromPath = inputDir + allFiles[f];
        toPath   = tmpDir   + allFiles[f];

        if (File.exists(fromPath)) {
            File.copy(fromPath, toPath);
            copiedCount++;
        } else {
            print("⚠️ Skipping missing file: " + fromPath);
        }
    }
}

if (copiedCount == 0) {
    print("⚠️  No DICOM (.dcm) files found — exiting.");
    File.delete(tmpDir);
    exit();
}

print("Copied " + copiedCount + " DICOM files to temp folder.");

// ---------------------- IMPORT FROM TEMP FOLDER ----------------------
run("Image Sequence...", "open=[" + tmpDir + "] sort");
title = getTitle();
print("Opened stack: " + title);

// Clean up temp folder immediately after import
File.delete(tmpDir);

// ---------------------- PREPROCESS ----------------------
if (!is("8-bit")) {
    run("8-bit");
}
run("Gaussian Blur...", "sigma=" + sigma);
setOption("BlackBackground", true);
setAutoThreshold("Otsu dark");
setOption("Calculate Threshold for Each Image", true);
run("Convert to Mask");

// ---------------------- ANALYSIS SETUP ----------------------
coreArea_in2 = PI * pow(coreDiameter_in / 2.0, 2.0);
getDimensions(width, height, channels, slices, frames);
n = slices;

header = "slice,depth_relative_ft,depth_absolute_ft,area_px_total,area_in2,eq_radius_in,eq_diameter_in,eq_area_in2,erosion_index\n";
out = "" + header;

// ---------------------- FIND VALID RANGE -------------------
top_slice_index = -1;
bottom_slice_index = -1;

for (i = 1; i <= n; i++) {
    setSlice(i);
    getHistogram(values, counts, 256);
    whitePx = coreIsWhite ? counts[255] : counts[0];
    totalPx = width * height;
    whiteFrac = 0;
    if (totalPx > 0) whiteFrac = whitePx / totalPx;

    if (!(whitePx > emptyAreaPxThreshold || whiteFrac >= emptyFracThreshold)) {
        if (top_slice_index == -1) top_slice_index = i;
        bottom_slice_index = i;
    }
}

if (top_slice_index == -1) {
    print("⚠️  No valid slices found!");
    exit();
}

print("Top valid slice: " + top_slice_index);
print("Bottom valid slice: " + bottom_slice_index);

// ---------------------- MAIN LOOP --------------------------
for (i = 1; i <= n; i++) {
    setSlice(i);
    getHistogram(values, counts, 256);
    whitePx = coreIsWhite ? counts[255] : counts[0];
    totalPx = width * height;
    whiteFrac = 0;
    if (totalPx > 0) whiteFrac = whitePx / totalPx;

    // Skip slices outside valid range
    if (i < top_slice_index || i > bottom_slice_index) {
        out = out + i + ",,,,,,,,\n";
        continue;
    }

    // Skip blank slices
    if (whitePx > emptyAreaPxThreshold || whiteFrac >= emptyFracThreshold) {
        out = out + i + ",,,,,,,,\n";
        continue;
    }

    relative_depth_ft = (i - top_slice_index) * voxelZ_ft;
    absolute_depth_ft = baseDepth_ft + relative_depth_ft;

    A_px = whitePx;
    A_in2 = A_px / pow(pixelsPerInch, 2.0);
    r_eq_in = sqrt(A_in2 / PI);
    d_eq_in = 2.0 * r_eq_in;
    areaEq_in2 = PI * r_eq_in * r_eq_in;
    erosionIndex = 1.0 - (A_in2 / coreArea_in2);

    // --- Edge overrides ---
    if (i >= top_slice_index && i < top_slice_index + nEdgeSlices) {
        erosionIndex = edgeErosionValue;
    }
    if (i <= bottom_slice_index && i > bottom_slice_index - nEdgeSlices) {
        erosionIndex = edgeErosionValue;
    }

    out = out + i + "," +
          d2s(relative_depth_ft, dec) + "," +
          d2s(absolute_depth_ft, dec) + "," +
          d2s(A_px, dec) + "," +
          d2s(A_in2, dec) + "," +
          d2s(r_eq_in, dec) + "," +
          d2s(d_eq_in, dec) + "," +
          d2s(areaEq_in2, dec) + "," +
          d2s(erosionIndex, dec) + "\n";
}

// ---------------------- SAVE OUTPUT ------------------------
outputCSV = inputDir + File.separator + "circle_area_results_inch_erosion.csv";
File.saveString(out, outputCSV);

print("✅ Results saved to: " + outputCSV);
print("Processed slices from " + top_slice_index + " to " + bottom_slice_index);
print("---------------------------------------------------");

close();
run("Quit");
