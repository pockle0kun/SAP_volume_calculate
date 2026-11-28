// bin_sequence.ijm  (ASCII-only)  - read a folder of single-slice TIFFs (virtual), bin 4x4x4 in chunks, save one small 16-bit stack
// runMacro("<path>/bin_sequence.ijm", "dir=<folder next to this macro> out=<file name>");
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
dir = baseDir + P("dir", "") + File.separator;
outF = baseDir + P("out", "binned.tif");
CH = 100; ZB = 4;
setBatchMode(true);
run("Close All");
print("\\Clear");
run("Image Sequence...", "open=[" + dir + "] sort use");
orig = getTitle(); n = nSlices;
print("sequence " + dir + ": " + getWidth() + " x " + getHeight() + " x " + n + ", " + bitDepth() + "-bit");
n4 = floor(n / ZB) * ZB; k = 0;
for (c = 1; c <= n4; c += CH) {
    ce = minOf(c + CH - 1, n4);
    selectWindow(orig);
    run("Duplicate...", "title=tmp duplicate range=" + c + "-" + ce);
    run("Bin...", "x=4 y=4 z=" + ZB + " bin=Average");
    rename("chunk" + IJ.pad(k, 3)); k++;
    print("chunk " + k + " done (slices " + c + "-" + ce + ")");
}
selectWindow(orig); close();
if (k > 1) run("Concatenate...", "all_open title=binned"); else rename("binned");
print("binned: " + getWidth() + " x " + getHeight() + " x " + nSlices);
saveAs("Tiff", outF);
setBatchMode(false);
run("Close All");
selectWindow("Log"); saveAs("Text", outF + "_log.txt");
print("DONE bin");
