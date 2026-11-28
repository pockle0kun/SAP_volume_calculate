"""Step 3 (wet scans): extract swollen SAP gel and compute its volume.

  dark  = gray < T  (T = ISO-50 threshold from step 2), inside the column,
          below the sand surface (+3 voxels) and above the bottom of the sand layer
  gel   = opening of dark by a ball of radius r (removes pore water between
          sand grains, keeps mm-sized gel bodies)
  then 3D connected components (26-connectivity) >= VMIN_MM3

Volume = number of gel voxels x (0.0284 mm)^3.
Sensitivity: T +/- 5 % of the water-sand contrast, r +/- 1 voxel.

Usage: python 03_wet_segment.py wet_EFP [r] [vmin_mm3]
"""
import sys, json, csv, importlib
import numpy as np
import tifffile
from scipy import ndimage as ndi
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from common import load, radius_map, save_json, OUT, VX_MM, VOX_MM3

step2 = importlib.import_module("02_wet_threshold")

name = sys.argv[1]
R_OPEN = int(sys.argv[2]) if len(sys.argv) > 2 else 4
VMIN_MM3 = float(sys.argv[3]) if len(sys.argv) > 3 else 0.01
P = json.load(open(OUT / f"threshold_{name}.json"))
c = P["circle"]; z0, z1 = P["sand_layer_z"]
surf = np.load(OUT / f"surface_{name}.npy")

v = ndi.gaussian_filter(load(name), 1.0)
Z, H, W = v.shape
Rm = radius_map((H, W), c["cx"], c["cy"])
inner = Rm < c["r"] - 2
zz = np.arange(Z)[:, None, None]
valid = inner[None] & (zz >= surf[None] + 3) & (zz <= z1)


def segment(T, r, vmin_mm3, keep_labels=False):
    dark = (v < T) & valid
    _, op = step2.opening_volume(dark, r)
    lab, n = ndi.label(op, structure=np.ones((3, 3, 3)))
    sizes = np.bincount(lab.ravel())
    keep = sizes >= vmin_mm3 / VOX_MM3
    keep[0] = False
    total = int(sizes[keep].sum())
    if not keep_labels:
        return total, int(keep.sum())
    # relabel kept objects 1..k, largest first
    ids = np.nonzero(keep)[0]
    ids = ids[np.argsort(-sizes[ids])]
    lut = np.zeros(len(sizes), np.uint16)
    lut[ids] = np.arange(1, len(ids) + 1)
    return total, len(ids), lut[lab], sizes[ids]


# --- refine the threshold: ISO-50 between the GEL interior and the saturated sand pack.
# Step 2 measured "water_ref" in any large dark body (it can be free water above
# the sand). The phase that is segmented here is the gel, so its own interior
# value is used: median gray >= 3 voxels inside the provisional gel objects.
T = P["iso50"]
hist_T = [T]
for it in range(5):
    _, n, lab, sizes = segment(T, R_OPEN, VMIN_MM3, keep_labels=True)
    big = np.isin(lab, np.nonzero(sizes * VOX_MM3 >= 0.5)[0] + 1)   # gel bodies >= 0.5 mm3
    inside = ndi.distance_transform_edt(big) >= 3
    gel_ref = float(np.median(v[inside]))
    T_new = 0.5 * (gel_ref + P["sand_ref"])
    print(f"  iter{it}: gel_ref {gel_ref:.0f} -> T {T_new:.0f}", flush=True)
    if abs(T_new - T) < 50:
        T = T_new; break
    T = T_new; hist_T.append(T)
gel_sd = float(np.std(v[inside]))
del big, inside

# air reference (gas) in this scan: interior of very dark bodies anywhere in the column
air_core = ndi.distance_transform_edt((v < 0.5 * P["water_ref"]) & inner[None]) >= 2
air_ref = float(np.median(v[air_core])) if air_core.sum() > 1000 else float("nan")
del air_core
gas_limit = 0.5 * (air_ref + gel_ref) if np.isfinite(air_ref) else -1

total, n, lab, sizes = segment(T, R_OPEN, VMIN_MM3, keep_labels=True)
print(f"{name}: T={T:.0f} r={R_OPEN} vmin={VMIN_MM3} -> {n} objects, {total*VOX_MM3:.3f} mm3", flush=True)

# per-object table
objs = ndi.find_objects(lab)
com = ndi.center_of_mass(np.ones_like(lab, dtype=np.uint8), lab, range(1, n + 1))
rows = []
for i in range(n):
    sl = objs[i]
    m = lab[sl] == i + 1
    zc, yc, xc = com[i]
    rr = Rm[sl[1], sl[2]][None].repeat(m.shape[0], 0)[m]
    rows.append(dict(id=i + 1, voxels=int(sizes[i]), volume_mm3=round(float(sizes[i] * VOX_MM3), 5),
                     z=round(zc, 1), y=round(yc, 1), x=round(xc, 1),
                     z_min=sl[0].start, z_max=sl[0].stop - 1,
                     min_dist_to_wall_mm=round(float((c["r"] - rr.max()) * VX_MM), 3),
                     mean_gray=round(float(v[sl][m].mean()), 0),
                     interior_median_gray=round(float(np.median(v[sl][ndi.binary_erosion(m, iterations=3)])), 0)
                     if ndi.binary_erosion(m, iterations=3).any() else None,
                     klass=("gas-containing (excluded)" if v[sl][m].mean() < gas_limit
                            else ("gel" if sizes[i] * VOX_MM3 >= 0.5 else "small (<0.5 mm3)"))))
with open(OUT / f"wet_objects_{name}.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)

tifffile.imwrite(OUT / f"wet_labels_{name}.tif", lab, imagej=True,
                 resolution=(1 / (VX_MM * 1000), 1 / (VX_MM * 1000)),
                 metadata={"unit": "um", "spacing": VX_MM * 1000})

# sensitivity
d = 0.05 * (P["sand_ref"] - gel_ref)
sens = {}
for lbl, TT, rr in [("T-5%", T - d, R_OPEN), ("T+5%", T + d, R_OPEN), ("Otsu", P["otsu"], R_OPEN),
                    ("r-1", T, R_OPEN - 1), ("r+1", T, R_OPEN + 1)]:
    tv, nn = segment(TT, rr, VMIN_MM3)
    sens[lbl] = dict(threshold=TT, radius=rr, objects=nn, volume_mm3=tv * VOX_MM3)
    print(f"  {lbl}: T={TT:.0f} r={rr} -> {nn} objects, {tv*VOX_MM3:.3f} mm3", flush=True)

vol_by = {}
for r_ in rows:
    vol_by[r_["klass"]] = vol_by.get(r_["klass"], 0) + r_["volume_mm3"]
print("  volume by class:", {k: round(x, 3) for k, x in vol_by.items()}, flush=True)
summary = dict(scan=name, threshold=T, threshold_iterations=hist_T,
               threshold_rule="ISO-50 between gel interior (gel_ref) and saturated sand pack (sand_ref)",
               gel_ref=gel_ref, gel_ref_sd=gel_sd, free_water_ref_step2=P["water_ref"], air_ref=air_ref,
               gas_limit=gas_limit, volume_by_class_mm3=vol_by,
               sand_ref=P["sand_ref"], opening_radius_vox=R_OPEN,
               opening_radius_um=R_OPEN * VX_MM * 1000, vmin_mm3=VMIN_MM3,
               voxel_mm=VX_MM, objects=n, total_volume_mm3=total * VOX_MM3,
               largest_mm3=[r["volume_mm3"] for r in rows[:10]], sensitivity=sens)
save_json(summary, f"wet_summary_{name}.json")

# overlay check images (3 depths)
fig, ax = plt.subplots(1, 3, figsize=(18, 6))
zs = [int(np.percentile([r["z"] for r in rows] or [Z // 2], q)) for q in (10, 50, 90)]
for a, z in zip(ax, zs):
    a.imshow(v[z], cmap="gray", vmin=gel_ref - 8000, vmax=P["sand_ref"] + 8000)
    a.contour(lab[z] > 0, [0.5], colors="r", linewidths=0.5)
    a.set_title(f"{name} z={z} (red = gel)"); a.axis("off")
fig.tight_layout(); fig.savefig(OUT / f"wet_overlay_{name}.png", dpi=80); plt.close(fig)
print("done", name)
