// SAP_refine_fullres.ijm  (ASCII-only paths)
// Coarse-to-fine: SAP objects are DETECTED at 1/4 scale (SAP_extract_v2.ijm),
// then the boundary is RE-MEASURED at full resolution, one slice at a time (low memory).
//  1) coarse mask (4x4x4 binned) is dilated by DIL coarse voxels in 3D (search band)
//  2) each full-res slice: Gaussian blur (SIGMA px) -> dark phase (< T) -> AND search band
//  3) SAP pixels are counted; volume = pixels * 7.1^3 um^3
// Run: runMacro("<path>/SAP_refine_fullres.ijm", "res=result_v2_001-300 z1=1 z2=300");
var arg = "";
arg = getArgument();
function P(key, def) {
    a = " " + arg + " ";
    i = indexOf(a, " " + key + "=");
    if (i < 0) return def;
    s = substring(a, i + lengthOf(key) + 2);
    return substring(s, 0, indexOf(s, " "));
}
baseDir = File.getParent(File.getParent(getInfo("macro.filepath"))) + File.separator;   // data folder = parent of macros/
inPath = baseDir + P("in", "1119_SAP_in_Sand_vol_11_1120_wet_calmEFP_1708361short.tif");
resDir = baseDir + P("res", "result_v2_001-300") + File.separator;
z1 = parseInt(P("z1", "1")); z2 = parseInt(P("z2", "300"));
T = parseInt(P("t", "140")); SIGMA = parseFloat(P("sigma", "2")); DIL = parseInt(P("dil", "1"));
VOXEL = parseFloat(P("voxel", "7.1")); ZB = 4;
checks = newArray(50, 150, 250);

setBatchMode(true);
run("Close All");
print("\\Clear");
print("refine: res=" + resDir + " z=" + z1 + "-" + z2 + " T=" + T + " sigma=" + SIGMA + " dil=" + DIL);
open(resDir + "SAP_mask_quarter.tif"); rename("cm");
run("Maximum 3D...", "x=" + DIL + " y=" + DIL + " z=" + DIL);   // search band
run("TIFF Virtual Stack...", "open=[" + inPath + "]");
orig = getTitle(); W = getWidth(); H = getHeight();
Table.create("refined");
total = 0; row = 0; lastK = -1;
for (z = z1; z <= z2; z++) {
    k = floor((z - z1) / ZB) + 1;
    if (k != lastK) {
        if (lastK > 0) { selectWindow("band"); close(); }
        selectWindow("cm"); setSlice(k);
        run("Duplicate...", "title=b0");
        run("Size...", "width=" + W + " height=" + H + " interpolation=None");
        rename("band"); lastK = k;
    }
    selectWindow(orig); setSlice(z);
    run("Duplicate...", "title=f");
    run("Gaussian Blur...", "sigma=" + SIGMA);
    setThreshold(0, T); run("Convert to Mask");
    imageCalculator("AND", "f", "band");
    selectWindow("f"); getStatistics(area, mean);
    cnt = round(W * H * mean / 255); total += cnt;
    Table.set("slice", row, z); Table.set("sap_pixels_fullres", row, cnt);
    Table.set("sap_area_mm2", row, cnt * VOXEL * VOXEL / 1e6); row++;
    for (c = 0; c < checks.length; c++) if (z == checks[c]) saveAs("Tiff", resDir + "refined_slice_" + IJ.pad(z, 4) + ".tif");
    close();
    if (z % 25 == 0) showProgress(z - z1, z2 - z1);
}
Table.save(resDir + "SAP_per_slice_fullres.csv");
vol = total * VOXEL * VOXEL * VOXEL;
print("SAP voxels (full res 7.1 um): " + total);
print("SAP volume (full res): " + (vol / 1e9) + " mm^3");
selectWindow("Log"); saveAs("Text", resDir + "Log_refine.txt");
setBatchMode(false);
run("Close All");
print("DONE refine");
