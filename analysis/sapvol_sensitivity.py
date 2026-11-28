"""SAP体積の感度分析. sapvol_measure.py と同じ範囲・同じ処理で、仮定の値を変えたときの体積を一度に数える.

カラムごとに出すもの(results/sapvol/sensitivity/<scan>.csv):
  - しきい値を ±10%, ±20%(ゲルと空気の差に対する割合)ずらしたときの体積(オープニング前の明るい体積)
  - オープニング半径 0 / 57 / 114 / 228 µm の体積
  - 境界を 0.1 mm 動かしたときの体積の増減(境界のすぐ内側 0.1 mm の層にある SAP の量)
      蓋の下面 / 下端(台座) / 管の内壁
  - 下端の決め方の幅: ゲルと台座の中間(50%)の代わりに 25% / 75% の値で横切る高さ(中央付近の中央値)

使い方: python sapvol_sensitivity.py <スキャン名> [...]
"""
import csv
import json
import os
import sys
import time

import numpy as np
from scipy import ndimage as ndi

import sapvol_lib as L
from sapvol_measure import bottom_full, OUT_DIR

CHUNK = 96
THR_STEPS = (-0.2, -0.1, 0.0, 0.1, 0.2)
RADII_UM = (0.0, 57.0, 114.0, 228.0)
SHELL_MM = 0.1


def bottom_crossings(scan, cfg, cols, H, vx):
    """中央付近(半径 6 mm 以内)の高さ方向の中央値で、ゲル→台座 の 25/50/75% を横切る z。"""
    nz = cfg["n_slices"]
    ped = cfg["pedestal"].get("level_last_slice")
    z0 = max(0, nz - int(4.0 / vx))
    crops = L.read_crops(scan, cols, H, z0, nz)
    xx, yy, rr = L.radial_grid(H)
    out = []
    for k, c in enumerate(cols):
        g = ndi.gaussian_filter(crops[k].astype(np.float32), 1.5)
        p = np.array([np.median(s[rr < 6.0 / vx]) for s in g])
        res = {}
        for f in (0.25, 0.5, 0.75):
            t = c["gel_ref"] + f * (ped - c["gel_ref"])
            dn = np.flatnonzero((p[:-1] >= t) & (p[1:] < t))
            if len(dn):
                j = dn[-1]
                res[f] = z0 + j + (p[j] - t) / (p[j] - p[j + 1])
            else:
                res[f] = float("nan")
        out.append(res)
    return out


def run(scan):
    t0 = time.time()
    cfg = json.load(open(os.path.join(L.PARAM_DIR, f"{scan}.json"), encoding="utf-8"))
    P = cfg["params"]
    vx = P["voxel_um"] / 1000.0
    v3 = vx ** 3
    H = cfg["crop_half_px"]
    nz = cfg["n_slices"]
    thr = cfg["threshold"]
    delta = cfg["gel_ref"] - cfg["air_ref"]
    rmax = max(RADII_UM) / P["voxel_um"]
    pad = int(np.ceil(2 * rmax)) + 4
    shell = SHELL_MM / vx
    xx, yy, rr = L.radial_grid(H)
    cols = cfg["columns"]
    geo = []
    for c in cols:
        zbot_lid = L.lid_top(c, xx, yy) + c["lid_thickness_mm"] / vx
        zmesh = bottom_full(c, xx, yy, nz, P["mesh_thickness_mm"] / vx)
        geo.append((zbot_lid, zmesh, rr < c["r_in_px"], rr >= c["r_in_px"] - shell))
    za = max(0, int(np.floor(min(g[0][g[2]].min() for g in geo))))
    zb = min(nz, int(np.ceil(max(g[1][g[2]].max() for g in geo))) + 1)
    keys = [f"thr{s:+.1f}" for s in THR_STEPS] + [f"open{int(r)}" for r in RADII_UM] + ["shell_lid", "shell_bottom", "shell_wall"]
    acc = [dict.fromkeys(keys, 0) for _ in cols]
    for s in range(za, zb, CHUNK):
        e = min(zb, s + CHUNK)
        rs, re_ = max(0, s - pad), min(nz, e + pad)
        crops = L.read_crops(scan, cols, H, rs, re_)
        zi = np.arange(rs, re_, dtype=np.float32)[:, None, None]
        core = slice(s - rs, s - rs + (e - s))
        for k, c in enumerate(cols):
            zbot_lid, zmesh, inside, wall_shell = geo[k]
            g = ndi.gaussian_filter(crops[k].astype(np.float32), P["smooth_sigma_vox"])
            region = (zi > zbot_lid) & (zi < zmesh) & inside
            r_std = P["opening_radius_um"] / P["voxel_um"]
            for st in THR_STEPS:  # しきい値はオープニング前の明るい体積で比べる(計算時間のため)
                b = (g > thr + st * delta) & region
                acc[k][f"thr{st:+.1f}"] += int(b[core].sum())
            b0 = (g > thr) & region
            for r_um in RADII_UM:
                o = b0 if r_um == 0 else (L.opening_edt(b0, r_um / P["voxel_um"]) & region)
                acc[k][f"open{int(r_um)}"] += int(o[core].sum())
                if r_um == P["opening_radius_um"]:
                    o_std = o
            acc[k]["shell_lid"] += int((o_std & (zi < zbot_lid + shell))[core].sum())
            acc[k]["shell_bottom"] += int((o_std & (zi > zmesh - shell))[core].sum())
            acc[k]["shell_wall"] += int((o_std & wall_shell)[core].sum())
        del crops
        print(f"  {scan}: z {e}/{zb}  {time.time() - t0:.0f}s", flush=True)
    bc = bottom_crossings(scan, cfg, cols, H, vx)
    rows = []
    for k, c in enumerate(cols):
        a = acc[k]
        row = dict(scan=scan, column=k, marker=c["marker"])
        for kk in keys:
            row[kk + "_mm3"] = round(a[kk] * v3, 2)
        for f in (0.25, 0.5, 0.75):
            row[f"bottom_z_{int(f * 100)}pct"] = round(bc[k][f], 2)
        row["bottom_25_75_span_mm"] = round((bc[k][0.25] - bc[k][0.75]) * vx, 3) if np.isfinite(bc[k][0.25] + bc[k][0.75]) else ""
        rows.append(row)
    d = os.path.join(OUT_DIR, "sensitivity")
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, f"{scan}.csv"), "w", newline="", encoding="utf-8-sig") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader(); w.writerows(rows)
    print(f"[done] {scan} {time.time() - t0:.0f}s", flush=True)


if __name__ == "__main__":
    for s in sys.argv[1:]:
        try:
            run(s)
        except Exception as e:
            import traceback
            traceback.print_exc()
            print(f"[error] {s}: {e}", file=sys.stderr, flush=True)
