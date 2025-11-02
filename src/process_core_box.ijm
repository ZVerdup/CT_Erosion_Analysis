// =====================================================================
//  Combined Macro: Direct DICOM import (headless + no prompts)
//  Version: 2025-10-28, for ImageJ 1.54q
//  Description:
//     • Imports DICOM stack (folder has only .dcm files)
//     • Converts → Blurs → Thresholds (Otsu, dark background) → Binary
//     • Finds top/bottom valid slices
//     • Computes per-slice depth, area, and erosion index
//     • Overrides edge slices
//     • Saves binary TIFF to sibling folder "Processed_TIFFs"
//     • Outputs CSV (valid slices only) + closes ImageJ cleanly
// =====================================================================

requires("1.54q");

// ---------------------- USER SETTINGS ----------------------
sigma = 1.5;                        // Gaussian blur sigma
pixelsPerInch = 71.5322;            // scale
coreDiameter_in = 4.0;              // full core diameter (in)
emptyAreaPxThreshold = 130000;      // threshold for blank slice
emptyFracThreshold = 0.99;
coreIsWhite = true;
dec = 6;

// Edge slice override
nEdgeSlices = 25;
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

if (!endsWith(inputDir, File.separator))
    inputDir = inputDir + File.separator;

print("===================================================");
print("Processing folder: " + inputDir);
print("Base depth (ft): " + baseDepth_ft);
print("===================================================");

setBatchMode(true);

// ---------------------- IMPORT STACK ----------------------
run("Image Sequence...", "open=[" + inputDir + "] sort");
title = getTitle();
print("Opened stack: " + title);

// ---------------------- PREPROCESS (FULL STACK, NO DIALOGS) ----------------------
getDimensions(width, height, channels, slices, frames);
depthBits = bitDepth();
if (depthBits != 8) {
    run("8-bit");
}

// Apply Gaussian blur
run("Gaussian Blur...", "sigma=" + sigma);
setOption("BlackBackground", true);

// Apply Otsu threshold and convert full stack to binary (no dialogs)
setAutoThreshold("Otsu dark no-reset");
run("Convert to Mask", "method=Otsu background=Dark calculate black");

// ---------------------- SAVE BINARY TIFF OUTSIDE DICOM FOLDER ----------------------
// Build a sibling folder "Processed_TIFFs" next to the current DICOM folder
norm = replace(inputDir, "\\", "/");
if (endsWith(norm, "/"))
    norm = substring(norm, 0, lengthOf(norm)-1);
parts = split(norm, "/");

// folderName = last path component (e.g., 2509-04C01B001H)
folderName = parts[lengthOf(parts)-1];

// parentDir = everything before the last component (with trailing '/')
parentDir = "";
for (p = 0; p < lengthOf(parts)-1; p++)
    parentDir = parentDir + parts[p] + "/";

outTiffDir = parentDir + "Processed_TIFFs/";
File.makeDirectory(outTiffDir);

outTiffPath = outTiffDir + folderName + "_binary.tif";
saveAs("Tiff", outTiffPath);
print("✅  Saved binary TIFF: " + outTiffPath);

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

    if (coreIsWhite)
        whitePx = counts[255];
    else
        whitePx = counts[0];

    totalPx = width * height;
    whiteFrac = 0;
    if (totalPx > 0)
        whiteFrac = whitePx / totalPx;

    if (!(whitePx > emptyAreaPxThreshold || whiteFrac >= emptyFracThreshold)) {
        if (top_slice_index == -1) top_slice_index = i;
        bottom_slice_index = i;
    }
}

if (top_slice_index == -1) {
    print("⚠️  No valid slices found!");
    // still save an empty CSV with just header for traceability
    outputCSV = inputDir + "circle_area_results_inch_erosion.csv";
    File.saveString(out, outputCSV);
    close();
    run("Quit");
    exit();
}

print("Top valid slice: " + top_slice_index);
print("Bottom valid slice: " + bottom_slice_index);

// ---------------------- MAIN LOOP (CSV only for VALID slices) ----------------------
for (i = 1; i <= n; i++) {
    setSlice(i);
    getHistogram(values, counts, 256);

    if (coreIsWhite)
        whitePx = counts[255];
    else
        whitePx = counts[0];

    totalPx = width * height;
    whiteFrac = 0;
    if (totalPx > 0)
        whiteFrac = whitePx / totalPx;

    // Skip slices outside valid range
    if (i < top_slice_index || i > bottom_slice_index)
        continue;

    // Skip blank slices
    if (whitePx > emptyAreaPxThreshold || whiteFrac >= emptyFracThreshold)
        continue;

    relative_depth_ft = (i - top_slice_index) * voxelZ_ft;
    absolute_depth_ft = baseDepth_ft + relative_depth_ft;

    A_px = whitePx;
    A_in2 = A_px / pow(pixelsPerInch, 2.0);
    r_eq_in = sqrt(A_in2 / PI);
    d_eq_in = 2.0 * r_eq_in;
    areaEq_in2 = PI * r_eq_in * r_eq_in;
    erosionIndex = 1.0 - (A_in2 / coreArea_in2);

    // --- Edge overrides ---
    if (i >= top_slice_index && i < top_slice_index + nEdgeSlices)
        erosionIndex = edgeErosionValue;
    if (i <= bottom_slice_index && i > bottom_slice_index - nEdgeSlices)
        erosionIndex = edgeErosionValue;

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
outputCSV = inputDir + "circle_area_results_inch_erosion.csv";
File.saveString(out, outputCSV);

print("✅  Results saved to: " + outputCSV);
print("Processed slices from " + top_slice_index + " to " + bottom_slice_index);
print("---------------------------------------------------");

close();
run("Quit");
