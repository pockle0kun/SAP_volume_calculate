"""Step 7: can water held in SAP gel be distinguished from free water by gray value?

(1) Expected contrast. Gray value is (close to) linear in the linear attenuation
    coefficient mu. A swollen gel is a mixture of polymer (volume fraction phi = 1/Q)
    and water:  mu_gel = phi*mu_SAP + (1-phi)*mu_water
    -> gel - water = phi*(mu_SAP - mu_water).
    mu ratios are taken from the scans themselves (assumes the same effective
    X-ray energy in the dry and wet scans):
      dry scan: k_SAP   = (SAP - air) / (quartz - air)
      wet scan: k_water = (water - air) / (quartz - air)
    -> mu_SAP/mu_water = k_SAP / k_water
    Q = volumetric swelling ratio (previous full-resolution analysis: EFP ~22, ZEB ~52).
(2) Observed: gray value of the gel as a function of depth below the gel
    surface (distance transform), compared with large free-water bodies in the
    same scan (dark bodies >= 6 voxels thick that are not gel) and with the
    radial trend of the reconstruction.

Output: results/gel_vs_water.json, results/gel_vs_water.png
"""
import json, csv
import numpy as np
import tifffile
from scipy import ndimage as ndi
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from common import load, radius_map, OUT, save_json

Q = {"EFP": 21.9, "ZEB": 51.6}       # previous analysis (SAP_overnight_summary_20261127.html)
refs = json.load(open(OUT / "fullres_refs.json"))
res = {}
fig, axs = plt.subplots(1, 2, figsize=(14, 5))
for ax, s in zip(axs, ["EFP", "ZEB"]):
    name = f"wet_{s}"
    T = json.load(open(OUT / f"threshold_{name}.json")); S = json.load(open(OUT / f"wet_summary_{name}.json"))
    Sd = json.load(open(OUT / f"dry_summary_dry_{s}.json"))
    c = T["circle"]
    v = ndi.gaussian_filter(load(name), 1.0)
    Z, H, W = v.shape
    lab = tifffile.imread(OUT / f"wet_labels_{name}.tif")
    objs = [o for o in csv.DictReader(open(OUT / f"wet_objects_{name}.csv")) if o["klass"] == "gel"]
    Rm = radius_map((H, W), c["cx"], c["cy"])
    # --- gel gray vs depth below the surface
    prof = {}
    for o in objs:
        g = lab == int(o["id"])
        d = ndi.distance_transform_edt(g)
        dd = np.arange(1, int(d.max()) + 1)
        med = [float(np.median(v[(d >= k) & (d < k + 1)])) for k in dd]
        prof[o["id"]] = dict(volume_mm3=float(o["volume_mm3"]), depth_vox=dd.tolist(), median=med,
                             deep_median=float(np.median(v[d >= 6])) if (d >= 6).any() else None,
                             deep_n=int((d >= 6).sum()))
        ax.plot(dd * 28.4, med, label=f"gel {o['id']} ({float(o['volume_mm3']):.1f} mm3)")
        del g, d
    # --- large free-water bodies (not gel): dark, >= 6 voxels from anything brighter, outside dilated gel
    gel_any = ndi.binary_dilation(lab > 0, iterations=6)
    inner = (Rm < c["r"] - 4)[None]
    darkT = 0.5 * (S["gel_ref"] + S["sand_ref"])
    free_core = (ndi.distance_transform_edt((v < darkT) & inner) >= 6) & ~gel_any
    # exclude gas (darker than half-way air/water)
    if np.isfinite(S["air_ref"]):
        free_core &= v > 0.5 * (S["air_ref"] + S["gel_ref"])
    fz = np.nonzero(free_core.any(axis=(1, 2)))[0]
    free = dict(n=int(free_core.sum()), median=float(np.median(v[free_core])) if free_core.any() else None,
                z_range=[int(fz.min()), int(fz.max())] if fz.size else None,
                sand_layer_z=T["sand_layer_z"])
    if free["median"] is not None:
        ax.axhline(free["median"], color="b", ls="--", label=f"free water body {free['median']:.0f}")
    # --- radial trend of the water/gel gray (cupping): deep gel voxels binned by radius
    deep = np.zeros_like(lab, bool)
    for o in objs:
        deep |= ndi.distance_transform_edt(lab == int(o["id"])) >= 6
    rr = np.broadcast_to(Rm[None], v.shape)
    rbins = np.linspace(0, c["r"], 8)
    radial = []
    for a, b in zip(rbins[:-1], rbins[1:]):
        sel = deep & (rr >= a) & (rr < b)
        radial.append(dict(r_mm=[round(a * 0.0284, 2), round(b * 0.0284, 2)], n=int(sel.sum()),
                           median=float(np.median(v[sel])) if sel.sum() > 100 else None))
    # --- expected polymer contrast
    air_wet = S["air_ref"]; water = S["gel_ref"]
    quartz_wet = refs[name]["quartz"]["median"]; quartz_dry = refs[f"dry_{s}"]["quartz"]["median"]
    air_dry = Sd["iterations"][0]["air_ref_bin4_measured"]
    sap_dry = Sd["sap_ref"]
    k_sap = (sap_dry - air_dry) / (quartz_dry - air_dry)
    k_w = (water - air_wet) / (quartz_wet - air_wet)
    ratio = k_sap / k_w
    # dry ZEB has no large air body (the measured "air" is not air), so its k_SAP
    # cannot be measured; the EFP ratio is used for both (both are polyacrylate SAPs)
    if s == "ZEB":
        ratio = res["EFP"]["mu_SAP_over_mu_water"]; k_sap = float("nan")
    phi = 1.0 / Q[s]
    expected = phi * (ratio - 1) * (water - air_wet)
    res[s] = dict(Q=Q[s], phi_polymer=phi, k_SAP_dry=k_sap, k_water_wet=k_w, mu_SAP_over_mu_water=ratio,
                  air_wet=air_wet, air_dry=air_dry, quartz_wet=quartz_wet, quartz_dry=quartz_dry, sap_dry=sap_dry,
                  water_gel_ref=water, expected_gel_minus_water_gray=expected,
                  water_quartz_contrast=quartz_wet - water,
                  expected_as_pct_of_water_quartz=100 * expected / (quartz_wet - water),
                  gel_depth_profiles=prof, free_water=free, radial_trend_deep_gel=radial)
    ax.set_xlabel("depth below gel surface (um)"); ax.set_ylabel("gray (16-bit)")
    ax.set_title(f"{name}: gel gray vs depth; expected polymer effect = {expected:.0f}")
    ax.legend(fontsize=7)
    print(s, {k: (round(x, 3) if isinstance(x, float) else x) for k, x in res[s].items()
              if k not in ("gel_depth_profiles", "radial_trend_deep_gel")}, flush=True)
    print("  radial:", [(r["r_mm"], r["median"] and round(r["median"])) for r in radial], flush=True)
    print("  deep medians:", {k: (round(p["volume_mm3"], 2), p["deep_median"] and round(p["deep_median"]), p["deep_n"]) for k, p in prof.items()}, flush=True)
fig.tight_layout(); fig.savefig(OUT / "gel_vs_water.png", dpi=90); plt.close(fig)
save_json(res, "gel_vs_water.json")
