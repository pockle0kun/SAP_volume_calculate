// crop_dry_particles.ijm (ASCII-only): crop full-resolution sub-volumes around dry SAP particles
baseDir = File.getParent(File.getParent(getInfo("macro.filepath"))) + File.separator;   // data folder = parent of macros/
outDir = baseDir + "Claude outputs" + File.separator + "dry_crops" + File.separator; File.makeDirectory(outDir);
setBatchMode(true); run("Close All");
function crop(folder, z1, z2, x, y, w, h, outName) {
  run("Image Sequence...", "open=[" + baseDir + folder + File.separator + "] sort use");
  orig = getTitle(); if (z2 > nSlices) z2 = nSlices;
  makeRectangle(x, y, w, h);
  run("Duplicate...", "title=c duplicate range=" + z1 + "-" + z2);
  saveAs("Tiff", outDir + outName); close(); selectWindow(orig); close();
  print("cropped " + outName);
}
crop("1119_SAP_in_Sand_vol_11_1120_dry_calmEFP_122847", 389, 512, 2604, 1604, 184, 168, "EFP_A.tif");
crop("1119_SAP_in_Sand_vol_11_1120_dry_calmEFP_122847", 321, 456, 1004, 2324, 144, 160, "EFP_B.tif");
crop("1119_SAP_in_Sand_vol_11_1120_dry_calmEFP_122847", 313, 444, 1308, 912, 156, 196, "EFP_C.tif");
crop("1119_SAP_in_Sand_vol_11_1120_dry_calmEFP_122847", 309, 432, 2400, 1948, 136, 128, "EFP_D.tif");
crop("1119_SAP_in_Sand_vol_11_1120_dry_calmEFP_122847", 409, 512, 2152, 1188, 144, 132, "EFP_E.tif");
crop("1119_SAP_in_Sand_vol_11_1120_dry_calmZEB_002917", 537, 772, 872, 1532, 268, 340, "ZEB_P1.tif");
crop("1119_SAP_in_Sand_vol_11_1120_dry_calmZEB_002917", 601, 776, 1312, 2268, 164, 228, "ZEB_P2.tif");
crop("1119_SAP_in_Sand_vol_11_1120_dry_calmZEB_002917", 725, 932, 100, 1216, 308, 264, "ZEB_P3.tif");
crop("1119_SAP_in_Sand_vol_11_1120_dry_calmZEB_002917", 797, 948, 96, 1512, 200, 164, "ZEB_P4.tif");
setBatchMode(false); print("DONE crops");
