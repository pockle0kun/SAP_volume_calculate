"""Step 2 (wet scans): decide the gray-value threshold and the opening radius
from the data itself, and record the evidence.

Threshold: ISO-50 (half-way) rule between the two pure-phase gray values.
  - sand reference  = mode of the sand peak in the histogram of the sand layer
  - water reference = median gray of the interior of large dark bodies
                      (gel / ponded water, >= 3 voxels inside the boundary)
  For a two-phase boundary blurred by the scanner (partial-volume effect), the
  50 % iso-value between the two phase values places the boundary where the
  blurred profile crosses the half-way point, so the volume is not biased
  toward either phase. Otsu's threshold is reported for comparison.

Opening radius: granulometry (opening spectrum) of the dark phase.
  The dark phase contains (a) pore water between sand grains, whose size is
  limited by the grain size (Toyoura sand, d50 ~ 0.2 mm), and (b) swollen gel,
  which is mm-sized. The volume that survives an opening with a ball of
  radius r is computed for r = 1..12 voxels; its derivative (pattern spectrum)
  is the size distribution. The radius is taken in the gap between the pore
  mode and the gel mode.

Usage: python 02_wet_threshold.py wet_EFP wet_ZEB
"""
import sys
import numpy as np
from scipy import ndimage as ndi
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from skimage.filters import threshold_otsu
from common import load, column_circle, radius_map, save_json, OUT, VX_MM


def sand_layer(v, inner):
    """z range where the column is filled with sand (plateau of the mean)."""
    m = np.array([v[z][inner].mean() for z in range(v.shape[0])])
    plateau = np.median(m[len(m) // 3: 2 * len(m) // 3])
    ok = np.nonzero(m > 0.95 * plateau)[0]
    return int(ok[0]), int(ok[-1]), m


def surface_map(bright, z_top_guess):
    """Per-(y,x) height of the sand surface: first z (from the top) where the
    local sand fraction in a 9x9 column window exceeds 0.3."""
    frac = ndi.uniform_filter(bright.astype(np.float32), size=(3, 9, 9))
    above = frac > 0.3
    first = np.argmax(above, axis=0)
    first[~above.any(0)] = bright.shape[0]
    return ndi.median_filter(first, size=15)


def opening_volume(mask, r):
    """Volume (voxels) of the morphological opening of mask by a ball of radius r,
    computed with Euclidean distance transforms."""
    er = ndi.distance_transform_edt(mask) > r
    if not er.any():
        return 0, er
    op = ndi.distance_transform_edt(~er) <= r
    op &= mask
    return int(op.sum()), op


if __name__ == "__main__":
    for name in sys.argv[1:] or ["wet_EFP", "wet_ZEB"]:
        v = load(name)
        v = ndi.gaussian_filter(v, 1.0)          # same light smoothing as the Fiji v2 macro
        Z, H, W = v.shape
        c = column_circle(v, Z // 3, 2 * Z // 3)
        R = radius_map((H, W), c["cx"], c["cy"])
        inner = R < c["r"] - 2
        z0, z1, zprof = sand_layer(v, R < c["r"] - 8)

        # --- sand reference: histogram mode of the bright peak in the sand layer
        vals = v[z0:z1 + 1][:, R < c["r"] - 8].ravel()
        t_otsu = float(threshold_otsu(vals[::7]))
        hist, edges = np.histogram(vals, bins=600, range=(0, 65535))
        x = 0.5 * (edges[1:] + edges[:-1])
        hs = np.convolve(hist, np.ones(7) / 7, "same")
        sel = x > t_otsu
        sand_ref = float(x[sel][np.argmax(hs[sel])])

        # --- water reference: interior of large dark bodies (iterate once from Otsu)
        T = t_otsu
        for it in range(2):
            dark = (v < T) & inner[None]
            dark[:z0] = False; dark[z1 + 1:] = False
            core = ndi.distance_transform_edt(dark) > 6      # >= 6 voxels (0.17 mm) from any non-dark voxel
            water_ref = float(np.median(v[core])) if core.any() else np.nan
            T = 0.5 * (water_ref + sand_ref)
        n_core = int(core.sum())
        water_sd = float(np.std(v[core]))

        # --- surface (exclude ponded water above the sand) using the final T
        bright = (v >= T) & inner[None]
        surf = surface_map(bright, z0)

        # --- granulometry of the dark phase inside the sand body
        dark = (v < T) & inner[None]
        zz = np.arange(Z)[:, None, None]
        dark &= zz >= (surf[None] + 3)
        dark[z1 + 1:] = False
        V0 = int(dark.sum())
        radii = list(range(1, 13))
        vols = []
        for r in radii:
            n, _ = opening_volume(dark, r)
            vols.append(n)
            print(f"{name} r={r} ({r*VX_MM*1000:.0f} um) opened volume {n*VX_MM**3:.2f} mm3 ({n/V0:.4f})", flush=True)
        spec = -np.diff([V0] + vols)                 # volume removed between r-1 and r

        res = dict(scan=name, circle=c, sand_layer_z=[z0, z1],
                   otsu=t_otsu, sand_ref=sand_ref, water_ref=water_ref, water_ref_sd=water_sd,
                   water_ref_voxels=n_core, iso50=T,
                   iso50_minus5pct=T - 0.05 * (sand_ref - water_ref),
                   iso50_plus5pct=T + 0.05 * (sand_ref - water_ref),
                   dark_volume_mm3=V0 * VX_MM ** 3,
                   granulometry=dict(radius_vox=radii, radius_um=[r * VX_MM * 1000 for r in radii],
                                     opened_voxels=vols, pattern_spectrum=spec.tolist()),
                   surface_median_z=float(np.median(surf[inner])))
        save_json(res, f"threshold_{name}.json")
        np.save(OUT / f"surface_{name}.npy", surf.astype(np.int16))

        fig, ax = plt.subplots(1, 3, figsize=(17, 4.6))
        ax[0].semilogy(x, hist + 1, color="0.3")
        for val, lab, col in [(water_ref, "water ref", "tab:blue"), (sand_ref, "sand ref", "tab:orange"),
                              (T, "ISO-50 threshold", "tab:red"), (t_otsu, "Otsu", "tab:green")]:
            ax[0].axvline(val, color=col, label=f"{lab} {val:.0f}")
        ax[0].set_xlim(0, 65535); ax[0].legend(fontsize=8); ax[0].set_title(f"{name}: histogram, sand layer z{z0}-{z1}")
        ax[1].bar([r * VX_MM * 1000 for r in radii], spec * VX_MM ** 3, width=20)
        ax[1].set_xlabel("ball radius (um)"); ax[1].set_ylabel("dark volume removed (mm3)")
        ax[1].set_title("pattern spectrum of the dark phase")
        zm = (z0 + z1) // 2
        ax[2].imshow(v[zm], cmap="gray", vmin=water_ref - 5000, vmax=sand_ref + 8000)
        ax[2].contour((v[zm] < T) & inner, [0.5], colors="r", linewidths=0.3)
        ax[2].set_title(f"z={zm}: red = below ISO-50")
        fig.tight_layout(); fig.savefig(OUT / f"threshold_{name}.png", dpi=90); plt.close(fig)
        print(name, {k: res[k] for k in ("sand_layer_z", "otsu", "sand_ref", "water_ref", "water_ref_sd", "iso50", "surface_median_z")}, flush=True)
