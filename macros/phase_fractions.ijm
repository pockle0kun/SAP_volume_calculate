// phase_fractions.ijm (ASCII-only)
// Per-slice phase fractions inside a circular ROI at FULL resolution (one slice at a time, low memory).
// Classes (after Gaussian blur SIGMA):  solid = v >= TS ;  gas = v < TG ;  liquid = TG <= v < TS
// If a coarse SAP mask (4x4x4 binned, same XY origin) is given, liquid/solid inside the mask are reported as SAP gel / solid-in-gel.
// Argument (| separated):  input|type(stack|seq)|TS|TG|sigma|cy|cx|r|mask(or -)|out.csv
var arg = ""; arg = getArgument(); p = split(arg, "|");
baseDir = File.getParent(File.getParent(getInfo("macro.filepath"))) + File.separator;   // data folder = parent of macros/
inp = baseDir + p[0]; typ = p[1]; TS = parseFloat(p[2]); TG = parseFloat(p[3]); SIG = parseFloat(p[4]);
cy = parseFloat(p[5]); cx = parseFloat(p[6]); r = parseFloat(p[7]); maskF = p[8]; outF = baseDir + p[9];
setBatchMode(true); run("Close All");
setOption("ScaleConversions", false);   // keep raw values when converting 32-bit -> 16-bit
if (typ == "seq") run("Image Sequence...", "open=[" + inp + File.separator + "] sort use");
else run("TIFF Virtual Stack...", "open=[" + inp + "]");
orig = getTitle(); n = nSlices; W = getWidth(); H = getHeight(); bd = bitDepth();
useMask = (maskF != "-");
if (useMask) { open(baseDir + maskF); rename("cm"); nm = nSlices; }
OFF = 0; if (useMask) OFF = 40000;
Table.create("phases"); row = 0; lastK = -1;
for (z = 1; z <= n; z++) {
    selectWindow(orig); setSlice(z); run("Duplicate...", "title=f");
    run("32-bit"); run("Gaussian Blur...", "sigma=" + SIG);
    run("16-bit");   // keeps original scale (8-bit values stay 0-255)
    if (useMask) {
        k = floor((z - 1) / 4) + 1;
        if (k <= nm) {
            if (k != lastK) {
                if (lastK > 0) { selectWindow("band"); close(); }
                selectWindow("cm"); setSlice(k); run("Duplicate...", "title=b0");
                run("Size...", "width=" + W + " height=" + H + " interpolation=None");
                run("Divide...", "value=255"); run("16-bit"); run("Multiply...", "value=" + OFF);   // 0 or OFF
                rename("band"); lastK = k;
            }
            imageCalculator("Add", "f", "band");
        }
    }
    selectWindow("f");
    makeOval(cx - r, cy - r, 2 * r, 2 * r);
    getHistogram(values, counts, 65536);
    nS = 0; nG = 0; nL = 0; gS = 0; gL = 0;
    for (v = 0; v < 65536; v++) {
        c = counts[v]; if (c == 0) continue;
        if (useMask && v >= OFF) { u = v - OFF; if (u >= TS) gS += c; else gL += c; }
        else { if (v >= TS) nS += c; else if (v < TG) nG += c; else nL += c; }
    }
    tot = nS + nG + nL + gS + gL;
    Table.set("slice", row, z); Table.set("n_roi", row, tot);
    Table.set("solid", row, nS / tot); Table.set("liquid", row, nL / tot); Table.set("gas", row, nG / tot);
    Table.set("sap_gel", row, gL / tot); Table.set("solid_in_gel", row, gS / tot);
    row++; close();
    if (z % 50 == 0) print("slice " + z + "/" + n);
}
Table.save(outF);
setBatchMode(false); run("Close All");
print("DONE phases -> " + outF);
