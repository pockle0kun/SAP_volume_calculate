"""Step 8: partition of the water in the wet scans by POSITION (inside vs outside the gel),
because gray value cannot separate gel water from free water (step 7).

Sand layer below the surface, inside the column (r < R - 8 voxels):
  V_layer      = volume of that region
  V_gel        = gel volume (step 3, class "gel" + "small")
  porosity n   from the mean gray of the non-gel sand layer (linear mixing; the
               scanner blur preserves the mean, so a 28 um voxel average is valid):
                 n = (quartz - mean) / (quartz - water)
  free water   = n * (V_layer - V_gel)          (pore water not held in gel)
  gel water    = V_gel * (1 - 1/Q)              (Q = volumetric swelling ratio)
quartz: full-resolution grain interior (step 6a). water: range between the large
free-water bodies and the deep gel interior (step 7), giving a range for n.
"""
import json
import numpy as np
import tifffile
from scipy import ndimage as ndi
from common import load, radius_map, OUT, save_json, VOX_MM3

Q = {"EFP": 21.9, "ZEB": 51.6}
refs = json.load(open(OUT / "fullres_refs.json"))
gv = json.load(open(OUT / "gel_vs_water.json"))
out = {}
for s in ["EFP", "ZEB"]:
    name = f"wet_{s}"
    T = json.load(open(OUT / f"threshold_{name}.json")); S = json.load(open(OUT / f"wet_summary_{name}.json"))
    c = T["circle"]; z1 = T["sand_layer_z"][1]
    surf = np.load(OUT / f"surface_{name}.npy")
    v = load(name)                                  # unsmoothed binned stack (mean-preserving)
    Z, H, W = v.shape
    lab = tifffile.imread(OUT / f"wet_labels_{name}.tif")
    Rm = radius_map((H, W), c["cx"], c["cy"])
    zz = np.arange(Z)[:, None, None]
    layer = (Rm < c["r"] - 8)[None] & (zz >= surf[None] + 3) & (zz <= z1)
    gel = (lab > 0) & layer
    non = layer & ~ndi.binary_dilation(lab > 0, iterations=2)
    V_layer = layer.sum() * VOX_MM3; V_gel = gel.sum() * VOX_MM3
    mean_non = float(v[non].mean())
    q = refs[name]["quartz"]["median"]
    w_lo = gv[s]["water_gel_ref"]; w_hi = gv[s]["free_water"]["median"]
    ws = sorted([w_lo, w_hi])
    n_vals = [(q - mean_non) / (q - w) for w in ws]
    res = dict(V_layer_mm3=V_layer, V_gel_mm3=V_gel, mean_gray_nongel=mean_non, quartz=q, water_range=ws,
               porosity_range=n_vals)
    for tag, n in zip(["water_low", "water_high"], n_vals):
        free = n * (V_layer - V_gel); gelw = V_gel * (1 - 1 / Q[s])
        res[tag] = dict(porosity=n, free_water_mm3=free, gel_water_mm3=gelw,
                        gel_water_fraction_of_all_water=gelw / (gelw + free))
    out[s] = res
    print(s, json.dumps(res, default=float)[:600], flush=True)
save_json(out, "water_budget.json")
