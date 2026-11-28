"""Step 6: gray values of pure phases at the ORIGINAL resolution (7.1 um), and the
question "can water held in SAP gel be told apart from free pore water?".

At 7.1 um the sand grains (~0.2 mm = ~28 px) and pores (50-100 um = 7-14 px)
are resolved, so the interior of each phase gives an (almost) pure gray value.

For each scan, full-resolution slices are read through the detected objects
(bin4 slice b = original files 4b..4b+3 in sorted order) and these classes
are measured (median, robust SD = 1.4826*MAD, n):
  quartz      : >= 4 px inside a sand grain (grain = above the slice Otsu level)
  pore fluid  : >= 3 px away from any sand pixel, outside gel/particles (+40 px)
                (wet: pore water; dry: pore air)
  gel / SAP   : inside the object (bin4 label upsampled, eroded 8 px) AND >= 3 px
                away from any sand pixel (sand grains trapped inside the gel are
                excluded so they do not bias the value)
To remove the radial trend of the reconstruction (cupping / beam hardening),
pore fluid is compared with gel at the same distance from the column axis
(+/- 0.5 mm ring around each object's radius).

Usage: python 06_fullres_water.py wet_EFP wet_ZEB dry_EFP dry_ZEB
"""
import sys, csv, json
from pathlib import Path
import numpy as np
import tifffile
from scipy import ndimage as ndi
from skimage.filters import threshold_otsu
from common import ROOT, OUT, save_json

FOLDERS = {
    "wet_EFP": "1119_SAP_in_Sand_vol_11_1120_wet_calmEFP_170836 (3)",
    "wet_ZEB": "1119_SAP_in_Sand_vol_11_1121_wet_calm_ZEB_021034 (2)",
    "dry_EFP": "1119_SAP_in_Sand_vol_11_1120_dry_calmEFP_122847",
    "dry_ZEB": "1119_SAP_in_Sand_vol_11_1120_dry_calmZEB_002917",
}
PX_MM = 0.0071


def rstat(a):
    if a.size == 0:
        return dict(n=0, median=None, rsd=None)
    med = float(np.median(a))
    return dict(n=int(a.size), median=med, rsd=float(1.4826 * np.median(np.abs(a - med))))


def run(name):
    kind = name.split("_")[0]
    files = sorted((ROOT / FOLDERS[name]).glob("*.tif"))
    lab = tifffile.imread(OUT / (f"wet_labels_{name}.tif" if kind == "wet" else f"dry_labels_{name}.tif"))
    summ = json.load(open(OUT / (f"wet_summary_{name}.json" if kind == "wet" else f"dry_summary_{name}.json")))
    zoff = summ.get("label_tif_z_offset", 0)
    objs = list(csv.DictReader(open(OUT / (f"wet_objects_{name}.csv" if kind == "wet" else f"dry_objects_{name}.csv"))))
    if kind == "wet":
        objs = [o for o in objs if o["klass"] == "gel"]
    else:
        objs = [o for o in objs if o["klass"].startswith("sieve")]
    circ = json.load(open(OUT / f"threshold_{name}.json"))["circle"] if (OUT / f"threshold_{name}.json").exists() else summ["circle"]
    cx, cy = circ["cx"] * 4 + 1.5, circ["cy"] * 4 + 1.5
    rows = []
    allq, allp = [], []
    for o in objs:
        oid = int(o["id"]); zb = int(round(float(o["z"])))
        for dz in (-2, 0, 2):                                      # three bin4 slices through the object
            b = zb + dz
            lb = b - zoff
            if lb < 0 or lb >= lab.shape[0] or 4 * b + 1 >= len(files):
                continue
            L = (lab[lb] == oid)
            if L.sum() < 20:
                continue
            img = tifffile.imread(files[4 * b + 1]).astype(np.float32)
            H, W = img.shape
            Lf = np.kron(L, np.ones((4, 4), bool))[:H, :W]
            g = ndi.gaussian_filter(img, 1.0)
            yy, xx = np.mgrid[:H, :W]
            rr = np.hypot(xx - cx, yy - cy)
            colr = circ["r"] * 4
            inside_col = rr < colr - 40
            t = threshold_otsu(g[inside_col][::5])
            sand = g >= t
            d_to_sand = ndi.distance_transform_edt(~sand)
            d_in_sand = ndi.distance_transform_edt(sand)
            obj_in = ndi.binary_erosion(Lf, iterations=8)
            other = np.zeros_like(Lf)
            other = ndi.binary_dilation(np.kron(lab[lb] > 0, np.ones((4, 4), bool))[:H, :W], iterations=40)
            r_obj = float(np.median(rr[Lf]))
            ring = (np.abs(rr - r_obj) < 0.5 / PX_MM) & inside_col
            gel = g[obj_in & (d_to_sand >= 3)]
            pore = g[ring & ~other & (d_to_sand >= 3)]
            quartz = g[ring & ~other & (d_in_sand >= 4)]
            allq.append(quartz); allp.append(pore)
            sg, sp, sq = rstat(gel), rstat(pore), rstat(quartz)
            row = dict(object=oid, bin4_z=b, file=files[4 * b + 1].name, r_mm=round(r_obj * PX_MM, 2),
                       otsu=round(float(t)), gel_or_sap_median=sg["median"], gel_or_sap_rsd=sg["rsd"], gel_or_sap_n=sg["n"],
                       pore_median=sp["median"], pore_rsd=sp["rsd"], pore_n=sp["n"],
                       quartz_median=sq["median"], quartz_rsd=sq["rsd"], quartz_n=sq["n"])
            if sg["median"] is not None and sp["median"] is not None and sq["median"] is not None:
                row["contrast_rel"] = (sg["median"] - sp["median"]) / (sq["median"] - sp["median"])
                # standard error of the difference of medians (approx. 1.2533*rsd/sqrt(n))
                row["diff"] = sg["median"] - sp["median"]
                row["diff_se"] = float(np.hypot(1.2533 * sg["rsd"] / np.sqrt(max(sg["n"], 1)),
                                                1.2533 * sp["rsd"] / np.sqrt(max(sp["n"], 1))))
            rows.append(row)
            print(name, {k: (round(x, 3) if isinstance(x, float) else x) for k, x in row.items()}, flush=True)
    if rows:
        with open(OUT / f"fullres_phases_{name}.csv", "w", newline="") as f:
            keys = sorted({k for r in rows for k in r}, key=lambda k: list(rows[0]).index(k) if k in rows[0] else 99)
            w = csv.DictWriter(f, fieldnames=keys); w.writeheader(); w.writerows(rows)
    q = np.concatenate(allq) if allq else np.array([]); p = np.concatenate(allp) if allp else np.array([])
    obj_med = [r["gel_or_sap_median"] for r in rows if r["gel_or_sap_median"] is not None]
    rel = [r["contrast_rel"] for r in rows if "contrast_rel" in r]
    res = dict(scan=name, quartz=rstat(q), pore=rstat(p),
               object_median_of_medians=float(np.median(obj_med)) if obj_med else None,
               contrast_rel_median=float(np.median(rel)) if rel else None,
               contrast_rel_min=float(np.min(rel)) if rel else None, contrast_rel_max=float(np.max(rel)) if rel else None,
               n_slices=len(rows))
    save_json(res, f"fullres_phases_{name}.json")
    print("SUMMARY", res, flush=True)


for n in sys.argv[1:]:
    run(n)
