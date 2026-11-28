"""Step 5 (dry scans): find dry SAP particles and compute their volume.

Why not a simple gray threshold: at 28.4 um (4x4x4 binned) the dry sand pack is
an unresolved mixture of quartz grains and air pores, and its average gray value
(~35-38k) is close to the gray value of dry SAP (~31k). Gray value alone cannot
separate them. What differs is TEXTURE: a SAP particle is homogeneous over a
region much larger than a sand grain, while the sand pack alternates between
grain and pore every few voxels.

Feature space per voxel (window 3 x 9 x 9 voxels = 85 x 256 x 256 um; flat in z
because the dry particles lie flat):
  m = local mean gray,  s = local standard deviation
Two classes in (m, s):
  SAP        : m ~ sap_ref, s small
  sand pack  : m ~ sand_ref, s large
Rules (each is a half-way rule between two measured class centres):
  m band : (air_ref+sap_ref)/2  <  m  <  (sap_ref+sand_ref)/2
  s      : s < (s_SAP + s_pack)/2
           s_SAP  = median s inside detected particles,
           s_pack = mode of s of sand-pack voxels whose m lies in the band
The SAP reference values are re-measured from the detected particles and the
rules iterated until stable. Seeds are 3D connected components (26-conn)
>= VMIN_SEED_MM3; each seed is grown into neighbouring voxels whose own (smoothed)
gray value lies in the m band, up to 4 voxels (half the window width), to recover
the particle rim lost to the window.

Usage: python 05_dry_segment.py dry_EFP
"""
import sys, csv, importlib
import numpy as np
import tifffile
from scipy import ndimage as ndi
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from skimage.filters import threshold_otsu
from common import load, column_circle, radius_map, save_json, OUT, VX_MM, VOX_MM3

step2 = importlib.import_module("02_wet_threshold")
name = sys.argv[1]
VMIN_SEED_MM3 = 0.005
SIEVE_MIN_MM3 = 0.05     # smaller than a 0.5 mm sieve particle -> reported separately
WIN = (3, 9, 9)
GROW = 4

v = ndi.gaussian_filter(load(name), 1.0)
Z, H, W = v.shape
c = column_circle(v, Z // 3, 2 * Z // 3)
Rm = radius_map((H, W), c["cx"], c["cy"])
inner = Rm < c["r"] - 2
z0, z1, _ = step2.sand_layer(v, Rm < c["r"] - 8)

vals = v[z0:z1 + 1][:, Rm < c["r"] - 8].ravel()
t_otsu = float(threshold_otsu(vals[::7]))
hist, edges = np.histogram(vals, bins=600, range=(0, 65535))
x = 0.5 * (edges[1:] + edges[:-1]); hs = np.convolve(hist, np.ones(7) / 7, "same")
sand_ref = float(x[x > t_otsu][np.argmax(hs[x > t_otsu])])
core = ndi.distance_transform_edt((v < t_otsu) & inner[None]) > 6
air_ref = float(np.median(v[core])); del core, vals

# work only on the sand layer (memory); z in tables is converted back to the full stack
v = v[z0:z1 + 1].copy()
m = ndi.uniform_filter(v, WIN)
s = np.sqrt(np.maximum(ndi.uniform_filter(v * v, WIN) - m * m, 0)).astype(np.float32)
body = np.broadcast_to((Rm < c["r"] - 6)[None], v.shape)   # keep seeds off the wall (edge artefacts)
EDGE0 = 3   # seeds touching the first/last 3 slices of the sand layer are end-plate structures
           # (bottom support / top surface), not SAP: they are homogeneous but have a different gray value


def detect(sap_ref, s_thr):
    lo, hi = 0.5 * (air_ref + sap_ref), 0.5 * (sap_ref + sand_ref)
    seed = (m > lo) & (m < min(hi, m_thr)) & (s < s_thr) & body
    lab, n = ndi.label(seed, structure=np.ones((3, 3, 3)))
    sz = np.bincount(lab.ravel()); ok = sz >= VMIN_SEED_MM3 / VOX_MM3; ok[0] = False
    ends = np.unique(np.concatenate([lab[:EDGE].ravel(), lab[-EDGE:].ravel()]))
    ok[ends] = False
    seed = ok[lab]
    near = ndi.binary_dilation(seed, structure=ndi.generate_binary_structure(3, 1), iterations=GROW)
    grown = near & (v > lo) & (v < hi) & inner[None]
    # keep only grown voxels connected to a seed
    lab2, n2 = ndi.label(grown | seed, structure=np.ones((3, 3, 3)))
    hit = np.unique(lab2[seed]); hit = hit[hit > 0]
    lut = np.zeros(n2 + 1, bool); lut[hit] = True
    return lut[lab2], lo, hi


# --- rules, fixed in one pass (no circular iteration) ---
# s_thr : 1st percentile of the local SD over the sand layer. At most 1 % of
#         sand-pack voxels pass the texture test; those pass only as isolated
#         specks, which the size filter (VMIN_SEED_MM3) removes. The threshold
#         scan (scan_dry.py) shows the detected particles do not change over a
#         plateau around this value.
# sap_ref: median gray of the seeds (low texture, not darker than the 5th
#          percentile of the layer, not brighter than the sand pack mode)
# band   : the neighbour of a SAP particle at 28 um is the dry sand PACK (an
#          unresolved grain/pore mixture, sand_ref). ISO-50 between SAP and the
#          pack on the bright side, and the same half-distance on the dark side.
EDGE = 3
PCT = 1.0
# The sand pack is the reference population. A dry SAP voxel must be an OUTLIER of
# the pack in BOTH features: smoother than 99 % of pack voxels (s < P1 of s) and
# darker than 99 % of pack voxels (m < P1 of m). Pack voxels that pass both by
# chance are isolated specks and are removed by the size filter.
pack = body.copy(); pack[:EDGE] = False; pack[-EDGE:] = False
pack &= np.abs(m - sand_ref) < 0.2 * sand_ref
s_thr = float(np.percentile(s[pack], PCT))
m_thr = float(np.percentile(m[pack], PCT)); del pack
seed0 = (s < s_thr) & (m < m_thr) & body
lab0, _ = ndi.label(seed0, structure=np.ones((3, 3, 3)))
VMIN_REF_MM3 = 0.005
sz0 = np.bincount(lab0.ravel()); ok0 = sz0 >= VMIN_REF_MM3 / VOX_MM3; ok0[0] = False
ok0[np.unique(np.concatenate([lab0[:EDGE].ravel(), lab0[-EDGE:].ravel()]))] = False
sv = m[ok0[lab0]]
sap_ref = float(np.median(sv))   # median local mean of the low-texture bodies
mlo0 = float(sv.min()) if sv.size else float("nan")
del lab0, seed0, sv
air_ref_bin = air_ref
air_ref = sap_ref - (sand_ref - sap_ref)      # dark-side bound mirrors the bright side (see header)
log = [dict(s_thr=s_thr, m_thr=m_thr, rule="seed: s < P1(pack s) and m < P1(pack m)", m_floor=mlo0, sap_ref=sap_ref,
            seed_voxels=int(ok0.sum()), air_ref_bin4_measured=air_ref_bin)]
print(name, log[-1], flush=True)
mask, lo, hi = detect(sap_ref, s_thr)
lab, n = ndi.label(mask, structure=np.ones((3, 3, 3)))
sizes = np.bincount(lab.ravel())[1:]
order = np.argsort(-sizes)
lut = np.zeros(n + 1, np.uint16); lut[order + 1] = np.arange(1, n + 1)
lab = lut[lab]; sizes = sizes[order]
objs = ndi.find_objects(lab)
com = ndi.center_of_mass(mask, lab, range(1, n + 1))
rows = []
for i in range(n):
    sl = objs[i]; mm = lab[sl] == i + 1
    rr = np.broadcast_to(Rm[sl[1], sl[2]], mm.shape)[mm]
    ext = [sl[k].stop - sl[k].start for k in range(3)]
    vol = float(sizes[i] * VOX_MM3)
    rows.append(dict(id=i + 1, voxels=int(sizes[i]), volume_mm3=round(vol, 5),
                     z=round(com[i][0] + z0, 1), y=round(com[i][1], 1), x=round(com[i][2], 1),
                     extent_z_mm=round(ext[0] * VX_MM, 3), extent_y_mm=round(ext[1] * VX_MM, 3), extent_x_mm=round(ext[2] * VX_MM, 3),
                     min_dist_to_wall_mm=round(float((c["r"] - rr.max()) * VX_MM), 3),
                     mean_gray=round(float(v[sl][mm].mean()), 0), mean_local_sd=round(float(s[sl][mm].mean()), 0),
                     klass="sieve-size SAP (>=0.05 mm3)" if vol >= SIEVE_MIN_MM3 else "small (<0.05 mm3)"))
with open(OUT / f"dry_objects_{name}.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
tifffile.imwrite(OUT / f"dry_labels_{name}.tif", lab, imagej=True,
                 resolution=(1 / (VX_MM * 1000), 1 / (VX_MM * 1000)), metadata={"unit": "um", "spacing": VX_MM * 1000})

# sensitivity: each rule moved by 5 % of its class separation
sens = {}
dsap = 0.05 * (sand_ref - sap_ref) * 2
for lbl, sr, st in [("sap_ref-5%", sap_ref - dsap, s_thr), ("sap_ref+5%", sap_ref + dsap, s_thr),
                    ("s_thr x0.9", sap_ref, 0.9 * s_thr), ("s_thr x1.1", sap_ref, 1.1 * s_thr)]:
    mk, _, _ = detect(sr, st)
    lb, nn = ndi.label(mk, structure=np.ones((3, 3, 3))); sz = np.bincount(lb.ravel())[1:]
    sens[lbl] = dict(sap_ref=sr, s_thr=st, objects=int(nn), volume_mm3=float(mk.sum() * VOX_MM3),
                     volume_sieve_size_mm3=float(sz[sz * VOX_MM3 >= SIEVE_MIN_MM3].sum() * VOX_MM3))
    print("  ", lbl, sens[lbl], flush=True)

vol_by = {}
for r_ in rows:
    vol_by[r_["klass"]] = vol_by.get(r_["klass"], 0) + r_["volume_mm3"]
summary = dict(scan=name, sand_layer_z=[z0, z1], label_tif_z_offset=z0, edge_slices_excluded=EDGE, circle=c, air_ref=air_ref, sand_ref=sand_ref, sap_ref=sap_ref,
               band=[lo, hi], s_thr=s_thr, window_vox=WIN, grow_vox=GROW, iterations=log,
               objects=n, total_volume_mm3=float(mask.sum() * VOX_MM3), volume_by_class_mm3=vol_by,
               sensitivity=sens)
save_json(summary, f"dry_summary_{name}.json")
print(name, "objects", n, "total", summary["total_volume_mm3"], vol_by, flush=True)

# evidence figure: (m, s) 2D histogram in the sand body, with the rules
fig, ax = plt.subplots(1, 2, figsize=(14, 5.5))
sel = body.copy(); sel[::2] = False
H2, xe, ye = np.histogram2d(m[sel], s[sel], bins=[300, 200], range=[[air_ref - 3000, sand_ref + 12000], [0, np.percentile(s[sel], 99.5)]])
ax[0].imshow(np.log10(H2.T + 1), origin="lower", aspect="auto", extent=[xe[0], xe[-1], ye[0], ye[-1]], cmap="magma")
mk = mask & sel
ax[0].scatter(m[mk][::5], s[mk][::5], s=1, c="cyan", alpha=0.3, label="detected SAP voxels")
ax[0].axvline(lo, color="w", ls="--"); ax[0].axvline(hi, color="w", ls="--"); ax[0].axhline(s_thr, color="w", ls=":")
ax[0].set_xlabel("local mean gray m"); ax[0].set_ylabel("local SD s"); ax[0].legend(loc="upper left", fontsize=8)
ax[0].set_title(f"{name}: feature space of the sand layer (log density)")
if rows:
    r0 = rows[0]; z = int(r0["z"]) - z0
    ax[1].imshow(v[z], cmap="gray", vmin=air_ref, vmax=sand_ref + 10000)
    ax[1].contour(lab[z] > 0, [0.5], colors="r", linewidths=0.6)
    ax[1].set_title(f"z={z + z0}: red = detected dry SAP")
fig.tight_layout(); fig.savefig(OUT / f"dry_evidence_{name}.png", dpi=85); plt.close(fig)
