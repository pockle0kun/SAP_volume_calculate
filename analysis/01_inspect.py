"""Step 1: column circle, z-profile and gray-value histograms of each scan.

Outputs results/inspect_<scan>.json and results/inspect_<scan>.png
"""
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from common import load, column_circle, radius_map, save_json, OUT

names = sys.argv[1:] or ["wet_EFP", "wet_ZEB", "dry_EFP", "dry_ZEB"]
for name in names:
    v = load(name)
    Z, H, W = v.shape
    c = column_circle(v, Z // 3, 2 * Z // 3)
    R = radius_map((H, W), c["cx"], c["cy"])
    inner = R < c["r"] - 8
    prof_mean = [float(v[z][inner].mean()) for z in range(Z)]
    prof_sd = [float(v[z][inner].std()) for z in range(Z)]
    # histogram of the middle half of the column, inside the circle
    zs = slice(Z // 4, 3 * Z // 4)
    vals = v[zs][:, inner].ravel()
    lo, hi = np.percentile(vals, [0.05, 99.95])
    hist, edges = np.histogram(vals, bins=512, range=(lo, hi))
    # outside the column (between image border and wall)
    outside = (R > c["r"] + 15)
    out_vals = v[zs][:, outside].ravel()
    res = dict(shape=[Z, H, W], circle=c, radius_mm=c["r"] * 0.0284,
               z_mean=prof_mean, z_sd=prof_sd,
               hist=hist.tolist(), edges=edges.tolist(),
               outside_median=float(np.median(out_vals)) if out_vals.size else None,
               pct={str(p): float(np.percentile(vals, p)) for p in (1, 5, 25, 50, 75, 95, 99)})
    save_json(res, f"inspect_{name}.json")
    fig, ax = plt.subplots(1, 3, figsize=(16, 4.5))
    ax[0].plot(prof_mean, label="mean"); ax[0].plot(prof_sd, label="SD"); ax[0].set_title(f"{name}: z profile (binned slice)"); ax[0].legend()
    ax[1].semilogy(0.5 * (edges[1:] + edges[:-1]), hist + 1); ax[1].set_title("histogram inside column, middle half")
    mid = v[Z // 2]
    ax[2].imshow(mid, cmap="gray"); t = np.linspace(0, 2 * np.pi, 400)
    ax[2].plot(c["cx"] + c["r"] * np.cos(t), c["cy"] + c["r"] * np.sin(t), "r-", lw=0.6)
    ax[2].set_title(f"z={Z//2}, r={c['r']:.1f} px ({c['r']*0.0284:.2f} mm)")
    fig.tight_layout(); fig.savefig(OUT / f"inspect_{name}.png", dpi=90); plt.close(fig)
    print(name, v.shape, "circle", {k: round(x, 1) for k, x in c.items()}, "pct", res["pct"], "outside", res["outside_median"], flush=True)
