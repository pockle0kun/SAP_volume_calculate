"""Step 4 (dry scans): reference gray values and band thresholds for dry SAP.

Dry SAP is intermediate between air and quartz sand. Three pure-phase
references are measured in each scan:
  air_ref  = median of the interior of large dark bodies (air above the sand,
             >= 6 voxels from anything brighter than the air/sand Otsu level)
  sand_ref = mode of the bright histogram peak in the sand layer
  sap_ref  = median of the interior of large homogeneous intermediate bodies
             (found iteratively: band -> opening r=6 -> interior)
Band thresholds (ISO-50 rule on each side of SAP):
  lower = (air_ref + sap_ref) / 2,  upper = (sap_ref + sand_ref) / 2
The band also contains the blurred air/sand interfaces of the sand pack;
these are thin (1-3 voxels) and are removed by an opening whose radius is
chosen from the granulometry of the band (pattern spectrum), as for the wet scans.

Usage: python 04_dry_threshold.py dry_EFP dry_ZEB
"""
import sys, importlib
import numpy as np
from scipy import ndimage as ndi
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from skimage.filters import threshold_otsu
from common import load, column_circle, radius_map, save_json, OUT, VX_MM

step2 = importlib.import_module("02_wet_threshold")

for name in sys.argv[1:] or ["dry_EFP", "dry_ZEB"]:
    v = ndi.gaussian_filter(load(name), 1.0)
    Z, H, W = v.shape
    c = column_circle(v, Z // 3, 2 * Z // 3)
    R = radius_map((H, W), c["cx"], c["cy"])
    inner = R < c["r"] - 2
    z0, z1, _ = step2.sand_layer(v, R < c["r"] - 8)
    vals = v[z0:z1 + 1][:, R < c["r"] - 8].ravel()
    t_otsu = float(threshold_otsu(vals[::7]))
    hist, edges = np.histogram(vals, bins=600, range=(0, 65535))
    x = 0.5 * (edges[1:] + edges[:-1])
    hs = np.convolve(hist, np.ones(7) / 7, "same")
    sel = x > t_otsu
    sand_ref = float(x[sel][np.argmax(hs[sel])])

    # air: whole scan (air above/below the sand), interior of dark bodies
    darkall = (v < t_otsu) & inner[None]
    core = ndi.distance_transform_edt(darkall) > 6
    air_ref = float(np.median(v[core])) if core.any() else float("nan")
    air_n = int(core.sum())
    del darkall, core

    # SAP: iterate band -> opening(6) -> interior median
    sap_ref = 0.5 * (air_ref + sand_ref)
    body = (np.zeros_like(v, bool))
    body[z0:z1 + 1] = True
    body &= inner[None]
    for it in range(3):
        lo, hi = 0.5 * (air_ref + sap_ref), 0.5 * (sap_ref + sand_ref)
        band = (v > lo) & (v < hi) & body
        inside = ndi.distance_transform_edt(band) > 6
        if not inside.any():
            break
        sap_ref = float(np.median(v[inside]))
        print(f"{name} iter{it}: band {lo:.0f}-{hi:.0f}, SAP interior voxels {int(inside.sum())}, sap_ref {sap_ref:.0f}", flush=True)
    sap_sd = float(np.std(v[inside])) if inside.any() else float("nan")
    lo, hi = 0.5 * (air_ref + sap_ref), 0.5 * (sap_ref + sand_ref)
    band = (v > lo) & (v < hi) & body
    V0 = int(band.sum())
    radii = list(range(1, 13)); vols = []
    for r in radii:
        n, _ = step2.opening_volume(band, r)
        vols.append(n)
        print(f"{name} r={r} ({r*VX_MM*1000:.0f} um) opened band volume {n*VX_MM**3:.4f} mm3", flush=True)
    spec = -np.diff([V0] + vols)
    res = dict(scan=name, circle=c, sand_layer_z=[z0, z1], otsu=t_otsu,
               air_ref=air_ref, air_ref_voxels=air_n, sand_ref=sand_ref,
               sap_ref=sap_ref, sap_ref_sd=sap_sd, sap_rel=(sap_ref - air_ref) / (sand_ref - air_ref),
               band_lower=lo, band_upper=hi, band_volume_mm3=V0 * VX_MM ** 3,
               granulometry=dict(radius_vox=radii, radius_um=[r * VX_MM * 1000 for r in radii],
                                 opened_voxels=vols, pattern_spectrum=spec.tolist()))
    save_json(res, f"threshold_{name}.json")
    fig, ax = plt.subplots(1, 2, figsize=(13, 4.6))
    ax[0].semilogy(x, hist + 1, color="0.3")
    for val, lab, col in [(air_ref, "air", "k"), (sap_ref, "SAP", "tab:red"), (sand_ref, "sand", "tab:orange"),
                          (lo, "band low", "tab:purple"), (hi, "band high", "tab:purple")]:
        ax[0].axvline(val, color=col, label=f"{lab} {val:.0f}")
    ax[0].legend(fontsize=8); ax[0].set_title(f"{name}: histogram, sand layer z{z0}-{z1}")
    ax[1].bar([r * VX_MM * 1000 for r in radii], spec * VX_MM ** 3, width=20)
    ax[1].set_yscale("log"); ax[1].set_xlabel("ball radius (um)"); ax[1].set_title("pattern spectrum of the SAP band")
    fig.tight_layout(); fig.savefig(OUT / f"threshold_{name}.png", dpi=90); plt.close(fig)
    print(name, {k: res[k] for k in ("sand_layer_z", "air_ref", "sap_ref", "sap_ref_sd", "sand_ref", "sap_rel", "band_lower", "band_upper")}, flush=True)
