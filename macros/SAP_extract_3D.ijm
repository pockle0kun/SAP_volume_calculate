// SAP_extract_3D.ijm
// Extract SAP (swollen superabsorbent polymer) from a CT stack of sand + SAP,
// using continuity in X, Y AND Z (3D opening + 3D connected-object size filter).
//
// How to run: Fiji > Plugins > Macros > Run...  (pick this file)
// Keep all paths ASCII-only (no Japanese): Fiji macros fail on Japanese path literals.
// 2026-11-26: thresholds changed for the 8-bit short.tif (THRESH 39700->140, ROI_T 25000->97)
// Everything is done at 1/4 scale in XY to fit in 16 GB RAM and to finish in minutes.
// Output (in the output folder):
//   SAP_mask_quarter.tif    binary mask of SAP (255 = SAP), 1/4 scale in XY
//   SAP_overlay_check.tif   RGB check stack (red outline of the SAP mask on the CT)
//   SAP_per_slice.csv       SAP pixel count per slice
//   (Log window)            total SAP voxels and volume
//
// Idea: sand grains are bright; SAP and pore water are both dark.
//  1) threshold -> dark phase (SAP + pores)
//  2) 3D opening with a ball bigger than the pore throats -> only thick, 3D-connected blobs survive
//  3) keep only 3D objects with at least MINVOX voxels (continuity along Z)

#@ File (label="Input TIF stack", style="open") inPath
#@ File (label="Output folder", style="directory") outDir
#@ Integer (label="First slice", value=1) z1
#@ Integer (label="Last slice (0 = to the end)", value=0) z2
#@ Float (label="Voxel size (um, isotropic)", value=7.1) VOXEL
#@ Integer (label="Dark-phase threshold (same bit depth as the stack; 8-bit short.tif: 140)", value=140) THRESH
#@ Integer (label="Sample-detection threshold (8-bit short.tif: 97)", value=97) ROI_T
#@ Integer (label="Opening radius XY (px, 1/4 scale)", value=6) RXY
#@ Boolean (label="Bin Z by 4 too (isotropic 28.4 um voxels)", value=true) ISO
#@ Integer (label="Opening radius Z (slices after binning)", value=6) RZ
#@ Integer (label="Min object volume (voxels after binning)", value=750) MINVOX
#@ Integer (label="ROI shrink for the final mask (px, 1/4 scale)", value=4) ROIER
#@ Integer (label="ROI shrink for finding seeds (px, 1/4 scale)", value=8) ROISEED
#@ Integer (label="Regrow of seeds toward the wall (px, 1/4 scale)", value=3) REGROW
#@ Integer (label="Min depth from wall (px, 1/4 scale; 0 = off)", value=45) WALLDEPTH
#@ Boolean (label="Use 3D Objects Counter size filter", value=true) USEOC

SC = 0.25;
setBatchMode(true);
run("Close All");
run("Options...", "iterations=1 count=1 black");

// ---- 1. open (virtual), copy the requested slices, shrink XY to 1/4 ----
run("TIFF Virtual Stack...", "open=[" + inPath + "]");
orig = getTitle();
n = nSlices;
// guard: thresholds must match the bit depth of the stack (8-bit max 255)
if (bitDepth() == 8 && (THRESH > 255 || ROI_T > 255)) {
    setBatchMode(false);
    exit("This stack is 8-bit, but THRESH=" + THRESH + " / ROI_T=" + ROI_T + " are 16-bit values.\nUse THRESH=140 and ROI_T=97 for the 8-bit short.tif.");
}
print("Stack: " + bitDepth() + "-bit, " + n + " slices");
if (z2 < 1 || z2 > n) z2 = n;
vw = VOXEL; vh = VOXEL; vd = VOXEL; unit = "um";   // vd is multiplied by ZB after binning
run("Duplicate...", "title=src duplicate range=" + z1 + "-" + z2);
selectWindow(orig); close();
selectWindow("src");
selectWindow("src");
ZB = 1;
if (ISO) ZB = round(1 / SC);
run("Bin...", "x=" + round(1 / SC) + " y=" + round(1 / SC) + " z=" + ZB + " bin=Average");   // block average: 4x4 (x ZB) voxels -> 1
rename("s4");
selectWindow("s4");
run("Gaussian Blur 3D...", "x=1 y=1 z=1");
vd = VOXEL * ZB;
setVoxelSize(vw / SC, vh / SC, vd, unit);
print("Slices " + z1 + "-" + z2 + ", voxel (1/4 scale): " + (vw / SC) + " x " + (vh / SC) + " x " + vd + " " + unit);

// ---- 2. sample region (round container). Convex hull so SAP touching the wall is kept ----
selectWindow("s4");
run("Duplicate...", "title=g duplicate");
run("Gaussian Blur...", "sigma=2 stack");
run("Z Project...", "projection=[Max Intensity]");
selectWindow("MAX_g");
getStatistics(areaG, meanG, minG, maxG);
print("ROI image: " + bitDepth() + "-bit, min=" + minG + " max=" + maxG + " mean=" + meanG);
TR = ROI_T;
if (maxG <= TR) {   // fixed threshold above every pixel: fall back to Otsu so the macro still runs
    setAutoThreshold("Otsu dark");
    getThreshold(loG, hiG);
    TR = loG;
    print("ROI_T too high for this stack; Otsu fallback threshold = " + TR);
}
setThreshold(TR, maxG);
run("Create Selection");
if (selectionType() == -1) {
    setBatchMode(false);
    exit("No sample region found (max=" + maxG + ", threshold=" + TR + "). Check the data.");
}
run("Convex Hull");
run("Fit Circle");   // the container is round: use a fitted circle, not the polygon hull
getSelectionBounds(rx, ry, rw, rh);
print("ROI circle (1/4 scale): x=" + rx + " y=" + ry + " diameter=" + rw + " px = " + (rw * VOXEL / SC / 1000) + " mm");
w = getWidth(); h = getHeight();
newImage("roi", "8-bit black", w, h, 1);
run("Restore Selection");
setColor(255);
fill();
run("Select None");
for (i = 0; i < ROIER; i++) run("Erode");
saveAs("Tiff", outDir + File.separator + "SAP_roi_circle.tif");
rename("roi");
run("Duplicate...", "title=roi2");
for (i = 0; i < ROISEED - ROIER; i++) run("Erode");
selectWindow("roi");
selectWindow("g"); close();
selectWindow("MAX_g"); close();

// ---- 3. dark phase inside the sample (SAP + pore water) ----
selectWindow("s4");
run("Duplicate...", "title=dark duplicate");
setThreshold(0, THRESH);
run("Convert to Mask", "method=Default background=Dark black");
imageCalculator("AND stack", "dark", "roi");

// ---- 4. 3D opening: only blobs thick in X, Y and Z survive ----
selectWindow("dark");
run("Duplicate...", "title=seed duplicate");
imageCalculator("AND stack", "seed", "roi2");   // seeds only well inside the wall (avoids the dark rim at the wall)
run("Minimum 3D...", "x=" + RXY + " y=" + RXY + " z=" + RZ);
run("Maximum 3D...", "x=" + RXY + " y=" + RXY + " z=" + RZ);
run("Maximum 3D...", "x=" + REGROW + " y=" + REGROW + " z=1");   // regrow toward the wall, limited by the dark mask below
imageCalculator("AND stack", "seed", "dark");
selectWindow("dark"); close();
// deep core of the sample: farther than WALLDEPTH from the wall
selectWindow("roi");
run("Duplicate...", "title=core");
for (i = 0; i < WALLDEPTH; i++) run("Erode");
selectWindow("roi"); close();
selectWindow("roi2"); close();

// ---- 5. keep only 3D-connected objects with enough volume (continuity along Z) ----
selectWindow("seed");
setVoxelSize(vw / SC, vh / SC, vd, unit);
if (USEOC) {
    run("3D Objects Counter", "threshold=128 slice=" + round(nSlices / 2) + " min.=" + MINVOX + " max.=999999999 objects statistics summary");
    selectWindow("Objects map of seed");
    rename("objmap");
    // ---- 5b. wall filter: keep only objects that reach the deep core (> WALLDEPTH px from the wall).
    //      Morphological reconstruction: start from (object AND core), then repeatedly dilate in 3D
    //      inside the object mask until nothing changes. Objects along the wall never get a marker.
    if (WALLDEPTH > 0) {
        selectWindow("objmap");
        setThreshold(1, 65535);
        run("Convert to Mask", "method=Default background=Dark black");
        run("Duplicate...", "title=marker duplicate");
        imageCalculator("AND stack", "marker", "core");
        prev = -1; it = 0;
        while (it < 200) {
            selectWindow("marker");
            run("Maximum 3D...", "x=4 y=4 z=4");
            imageCalculator("AND stack", "marker", "objmap");
            cur = 0;
            for (i = 1; i <= nSlices; i++) { setSlice(i); getStatistics(a_, m_); cur += m_; }
            it++;
            if (cur == prev) it = 999;
            prev = cur;
        }
        selectWindow("objmap"); close();
        selectWindow("marker"); rename("objmap");
        print("Wall filter: objects that stay within " + WALLDEPTH + " px of the wall were removed");
    }
    selectWindow("objmap");
    setThreshold(1, 65535);
    run("Convert to Mask", "method=Default background=Dark black");
    rename("sap");
    selectWindow("seed"); close();
    selectWindow("core"); close();
} else {
    selectWindow("seed");
    rename("sap");
}

// ---- 6. save mask first, then count ----
selectWindow("sap");
saveAs("Tiff", outDir + File.separator + "SAP_mask_quarter.tif");
rename("sap");

Table.create("SAP_per_slice");
total = 0;
for (i = 1; i <= nSlices; i++) {
    setSlice(i);
    getStatistics(area, mean);
    cnt = round(getWidth() * getHeight() * mean / 255);   // pixel count (not calibrated area)
    total += cnt;
    Table.set("first_original_slice", i - 1, z1 + (i - 1) * ZB);
    Table.set("last_original_slice", i - 1, z1 + i * ZB - 1);
    Table.set("sap_voxels_binned", i - 1, cnt);
    Table.set("sap_area_mm2_mean", i - 1, cnt * (vw / SC) * (vh / SC) / 1e6);
}
Table.update;
Table.save(outDir + File.separator + "SAP_per_slice.csv");
volume = total * (vw / SC) * (vh / SC) * vd;
print("SAP voxels (1/4 scale): " + total);
print("SAP volume: " + volume + " um^3 = " + (volume / 1e9) + " mm^3 = " + (volume / 1e12) + " L");

// ---- 7. overlay for visual check ----
selectWindow("s4");
setMinAndMax(10000, 60000);
run("Duplicate...", "title=gray duplicate");
run("8-bit");
selectWindow("sap");
run("Duplicate...", "title=edge duplicate");
run("Outline", "stack");
run("Merge Channels...", "c1=edge c4=gray");
saveAs("Tiff", outDir + File.separator + "SAP_overlay_check.tif");

setBatchMode(false);
showMessage("SAP extraction finished", "Outputs saved in:\n" + outDir + "\n\nSAP voxels (1/4 scale): " + total);
