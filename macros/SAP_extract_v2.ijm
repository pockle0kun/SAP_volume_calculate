// SAP_extract_v2.ijm  (ASCII-only paths)
// Two changes from v1, to also catch small / thin SAP particles:
//  (a) smaller 3D opening ball (RXY/RZ) so thin SAP (~0.3 mm) survives
//  (b) hysteresis: an object is kept only if it contains a dark core (smoothed value < TCORE).
//      Swollen SAP gel is homogeneous and darker than any pore-throat cluster between sand grains,
//      so the core test removes pore clusters that the smaller ball lets through.
//  Kept from v1: 3D connectivity + min volume, wall filter (object must reach > WALLDEPTH px from wall).
// Run:  runMacro("<path>/SAP_extract_v2.ijm", "z1=1 z2=100 out=result_v2_001-100");
// Any parameter below can be overridden in the argument string as key=value.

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
outDir = baseDir + P("out", "result_v2");
z1 = parseInt(P("z1", "1"));  z2 = parseInt(P("z2", "0"));
VOXEL = parseFloat(P("voxel", "7.1"));
THRESH = parseInt(P("thresh", "140"));    // dark phase (8-bit, smoothed)
TCORE = parseInt(P("tcore", "115"));      // dark core required inside each object
ROI_T = parseInt(P("roi_t", "97"));
RXY = parseInt(P("rxy", "3"));  RZ = parseInt(P("rz", "3"));
MINVOX = parseInt(P("minvox", "500"));
ROIER = 4; ROISEED = 8; REGROW = parseInt(P("regrow", "3"));
WALLDEPTH = parseInt(P("walldepth", "45"));
CH = 100;   // slices loaded at a time (memory)
File.makeDirectory(outDir);

SC = 0.25; ZB = 4;
setBatchMode(true);
run("Close All");
print("\\Clear");
run("Options...", "iterations=1 count=1 black");

// ---- 1. load in chunks, bin 4x4x4 ----
run("TIFF Virtual Stack...", "open=[" + inPath + "]");
orig = getTitle(); n = nSlices;
if (bitDepth() == 8 && (THRESH > 255 || ROI_T > 255)) exit("8-bit stack but 16-bit thresholds");
if (z2 < 1 || z2 > n) z2 = n;
z2 = z1 + floor((z2 - z1 + 1) / ZB) * ZB - 1;
k = 0;
for (c = z1; c <= z2; c += CH) {
    ce = minOf(c + CH - 1, z2);
    selectWindow(orig);
    run("Duplicate...", "title=tmp duplicate range=" + c + "-" + ce);
    run("Bin...", "x=4 y=4 z=" + ZB + " bin=Average");
    rename("chunk" + IJ.pad(k, 3)); k++;
}
selectWindow(orig); close();
if (k > 1) run("Concatenate...", "all_open title=s4");
else rename("s4");
selectWindow("s4");
run("Gaussian Blur 3D...", "x=1 y=1 z=1");
vx = VOXEL / SC; vd = VOXEL * ZB;
setVoxelSize(vx, vx, vd, "um");
print("v2  slices " + z1 + "-" + z2 + "  voxel " + vx + " um  THRESH=" + THRESH + " TCORE=" + TCORE + " RXY=" + RXY + " RZ=" + RZ + " MINVOX=" + MINVOX);

// ---- 2. round sample ROI ----
run("Duplicate...", "title=g duplicate");
run("Gaussian Blur...", "sigma=2 stack");
run("Z Project...", "projection=[Max Intensity]");
selectWindow("MAX_g");
setThreshold(ROI_T, 255);
run("Create Selection");
run("Convex Hull");
run("Fit Circle");
getSelectionBounds(rx, ry, rw, rh);
print("ROI circle diameter = " + (rw * vx / 1000) + " mm");
w = getWidth(); h = getHeight();
newImage("roi", "8-bit black", w, h, 1);
run("Restore Selection"); setColor(255); fill(); run("Select None");
for (i = 0; i < ROIER; i++) run("Erode");
run("Duplicate...", "title=roi2");
for (i = 0; i < ROISEED - ROIER; i++) run("Erode");
selectWindow("roi"); run("Duplicate...", "title=core");
for (i = 0; i < WALLDEPTH; i++) run("Erode");
selectWindow("g"); close(); selectWindow("MAX_g"); close();

// ---- 3. dark phase and dark-core marker ----
selectWindow("s4");
run("Duplicate...", "title=dark duplicate");
setThreshold(0, THRESH); run("Convert to Mask", "method=Default background=Dark black");
imageCalculator("AND stack", "dark", "roi");
selectWindow("s4");
run("Duplicate...", "title=deep duplicate");
setThreshold(0, TCORE); run("Convert to Mask", "method=Default background=Dark black");
imageCalculator("AND stack", "deep", "roi");

// ---- 4. 3D opening (smaller ball) ----
selectWindow("dark");
run("Duplicate...", "title=seed duplicate");
imageCalculator("AND stack", "seed", "roi2");
run("Minimum 3D...", "x=" + RXY + " y=" + RXY + " z=" + RZ);
run("Maximum 3D...", "x=" + RXY + " y=" + RXY + " z=" + RZ);
run("Maximum 3D...", "x=" + REGROW + " y=" + REGROW + " z=1");
imageCalculator("AND stack", "seed", "dark");
selectWindow("dark"); close();

// ---- 5. 3D objects >= MINVOX ----
selectWindow("seed");
setVoxelSize(vx, vx, vd, "um");
run("3D OC Options", "volume nb_of_obj._voxels centroid bounding_box dots_size=5 font_size=10 redirect_to=none");   // reset: options persist between runs
run("3D Objects Counter", "threshold=128 slice=1 min.=" + MINVOX + " max.=999999999 objects");
selectWindow("Objects map of seed");
setThreshold(1, 65535); run("Convert to Mask", "method=Default background=Dark black");
rename("obj");
selectWindow("seed"); close();

// morphological reconstruction: keep objects of 'mask' that touch 'marker'
function reconstruct(marker, mask) {
    prev = -1; it = 0;
    while (it < 300) {
        selectWindow(marker);
        run("Maximum 3D...", "x=3 y=3 z=3");
        imageCalculator("AND stack", marker, mask);
        cur = 0;
        for (i = 1; i <= nSlices; i++) { setSlice(i); getStatistics(a_, m_); cur += m_; }
        it++;
        if (cur == prev) it = 999;
        prev = cur;
    }
}
// 5a. dark-core test
selectWindow("obj"); run("Duplicate...", "title=mk duplicate");
imageCalculator("AND stack", "mk", "deep");
reconstruct("mk", "obj");
selectWindow("obj"); close(); selectWindow("deep"); close();
selectWindow("mk"); rename("obj");
// 5b. wall filter
if (WALLDEPTH > 0) {
    selectWindow("obj"); run("Duplicate...", "title=mk duplicate");
    imageCalculator("AND stack", "mk", "core");
    reconstruct("mk", "obj");
    selectWindow("obj"); close();
    selectWindow("mk"); rename("obj");
}
selectWindow("core"); close(); selectWindow("roi"); close(); selectWindow("roi2"); close();
selectWindow("obj"); rename("sap");
saveAs("Tiff", outDir + File.separator + "SAP_mask_quarter.tif"); rename("sap");

// ---- 6. per-object table (volume, centroid, bbox) and per-slice table ----
setVoxelSize(vx, vx, vd, "um");
run("3D OC Options", "volume surface nb_of_obj._voxels mean_gray_value std_dev_gray_value minimum_gray_value centroid bounding_box dots_size=5 font_size=10 redirect_to=s4");
run("3D Objects Counter", "threshold=128 slice=1 min.=1 max.=999999999 statistics");
tl = getList("window.titles"); stt = "";
for (i = 0; i < tl.length; i++) if (startsWith(tl[i], "Statistics for")) stt = tl[i];
if (stt != "") Table.save(outDir + File.separator + "SAP_objects.csv", stt);
else print("WARNING: object statistics table not found");
selectWindow("sap");
Table.create("per_slice");
total = 0;
for (i = 1; i <= nSlices; i++) {
    setSlice(i); getStatistics(area, mean);
    cnt = round(getWidth() * getHeight() * mean / 255); total += cnt;
    Table.set("first_slice", i - 1, z1 + (i - 1) * ZB);
    Table.set("sap_voxels_binned", i - 1, cnt);
    Table.set("sap_area_mm2", i - 1, cnt * vx * vx / 1e6);
}
Table.save(outDir + File.separator + "SAP_per_slice.csv");
vol = total * vx * vx * vd;
print("SAP voxels: " + total + "   SAP volume: " + (vol / 1e9) + " mm^3");

// ---- 7. overlay ----
selectWindow("s4"); setMinAndMax(60, 220);
run("Duplicate...", "title=gray duplicate"); run("8-bit");
selectWindow("sap"); run("Duplicate...", "title=edge duplicate"); run("Outline", "stack");
run("Merge Channels...", "c1=edge c4=gray");
saveAs("Tiff", outDir + File.separator + "SAP_overlay_check.tif");
selectWindow("Log"); saveAs("Text", outDir + File.separator + "Log.txt");
setBatchMode(false);
run("Close All");
print("DONE v2 -> " + outDir);
