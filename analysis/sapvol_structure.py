"""SAPカラムの中の構造: 高さごとの充填率と、空気のすき間の大きさ.

sapvol_measure.py と同じ範囲・同じしきい値で、
  1) 高さごとの充填率(蓋の下面からの深さ 0.5 mm ごと、SAP ÷ 範囲)  … 全スキャン
  2) 空気のすき間の大きさ(グラニュロメトリ)                      … 指定したスキャン(--pores)
     範囲の中の空気(しきい値より暗い所)を 1/2 縮小(56 µm)し、半径 r の球でオープニングしたあとに
     残る空気の割合を r ごとに出す。「半径 r の球が入るすき間」に入っている空気の割合 = すき間の大きさの分布。
     (オープニング後の SAP にしていないので、SAP に付いていない細い水膜も「SAP」側に入る点に注意)
使い方: python sapvol_structure.py [--pores SCAN ...]    /  図だけ: python sapvol_structure.py --plot
出力:   results/sapvol/structure/profile_<scan>.csv, pores_<scan>.csv, fill_profile.png, pore_size.png
"""
import csv
import json
import os
import sys
import time

import numpy as np
from scipy import ndimage as ndi

import sapvol_lib as L
from sapvol_measure import bottom_full

OUT = os.path.join(L.BASE, "results", "sapvol", "structure")
CHUNK = 96
BIN_MM = 0.5
PORE_R_VOX2 = (1, 2, 3, 4, 6, 8, 12, 16, 24)  # 1/2 縮小での半径(1 = 56 µm)


def run(scan, pores):
    t0 = time.time()
    cfg = json.load(open(os.path.join(L.PARAM_DIR, f"{scan}.json"), encoding="utf-8"))
    P = cfg["params"]
    vx = P["voxel_um"] / 1000.0
    H = cfg["crop_half_px"]
    nz = cfg["n_slices"]
    thr = cfg["threshold"]
    xx, yy, rr = L.radial_grid(H)
    cols = cfg["columns"]
    geo = []
    for c in cols:
        zl = L.lid_top(c, xx, yy) + c["lid_thickness_mm"] / vx
        zb = bottom_full(c, xx, yy, nz, P["mesh_thickness_mm"] / vx)
        geo.append((zl, zb, rr < c["r_in_px"]))
    za = max(0, int(np.floor(min(g[0][g[2]].min() for g in geo))))
    zb_ = min(nz, int(np.ceil(max(g[1][g[2]].max() for g in geo))) + 1)
    nbin = int(np.ceil((zb_ - za) * vx / BIN_MM)) + 2
    reg = np.zeros((len(cols), nbin)); sap = np.zeros((len(cols), nbin))
    air2 = [[] for _ in cols]
    for s in range(za, zb_, CHUNK):
        e = min(zb_, s + CHUNK)
        if pores and (e - s) % 2:
            e = min(zb_, e + 1)
        crops = L.read_crops(scan, cols, H, max(0, s - 4), min(nz, e + 4))
        off = s - max(0, s - 4)
        zi = np.arange(s, e, dtype=np.float32)[:, None, None]
        for k, c in enumerate(cols):
            zl, zbt, inside = geo[k]
            g = ndi.gaussian_filter(crops[k].astype(np.float32), P["smooth_sigma_vox"])[off:off + (e - s)]
            region = (zi > zl) & (zi < zbt) & inside
            bright = (g > thr) & region
            # 深さ = 蓋の下面(その場所の)からの距離
            depth = ((zi - zl) * vx / BIN_MM).astype(np.int32)
            dr = depth[region]
            reg[k] += np.bincount(np.clip(dr, 0, nbin - 1), minlength=nbin)[:nbin]
            sap[k] += np.bincount(np.clip(depth[bright], 0, nbin - 1), minlength=nbin)[:nbin]
            if pores:
                a = (region & ~bright).astype(np.float32)
                m = region.astype(np.float32)
                n2 = (e - s) // 2 * 2
                a = a[:n2]; m = m[:n2]
                sh = (n2 // 2, a.shape[1] // 2, 2, a.shape[2] // 2, 2)
                a2 = a[:, :sh[1] * 2, :sh[3] * 2].reshape(n2 // 2, 2, sh[1], 2, sh[3], 2).mean(axis=(1, 3, 5))
                m2 = m[:, :sh[1] * 2, :sh[3] * 2].reshape(n2 // 2, 2, sh[1], 2, sh[3], 2).mean(axis=(1, 3, 5))
                air2[k].append(np.stack([a2 >= 0.5, m2 >= 0.5]))
        del crops
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, f"profile_{scan}.csv"), "w", newline="", encoding="utf-8-sig") as f:
        w = csv.writer(f)
        w.writerow(["depth_mm"] + [f"c{k}_fill_pct" for k in range(len(cols))] + [f"c{k}_region_mm3" for k in range(len(cols))])
        for b in range(nbin):
            if reg[:, b].sum() == 0:
                continue
            w.writerow([round((b + 0.5) * BIN_MM, 2)]
                       + [round(100 * sap[k, b] / reg[k, b], 2) if reg[k, b] > 0 else "" for k in range(len(cols))]
                       + [round(reg[k, b] * vx ** 3, 2) for k in range(len(cols))])
    if pores:
        rows = []
        for k, c in enumerate(cols):
            v = np.concatenate(air2[k], axis=1)
            air, inreg = v[0], v[1]
            n_air = air.sum()
            row = dict(column=k, marker=c["marker"], air_mm3=round(float(n_air) * (2 * vx) ** 3, 1))
            for r in PORE_R_VOX2:
                o = L.opening_edt(air, r) & inreg
                row[f"r{int(r * 2 * P['voxel_um'])}um"] = round(float(o.sum()) / max(n_air, 1), 4)
            rows.append(row)
        with open(os.path.join(OUT, f"pores_{scan}.csv"), "w", newline="", encoding="utf-8-sig") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            w.writeheader(); w.writerows(rows)
    print(f"[done] {scan} {time.time() - t0:.0f}s", flush=True)


def plot_all():
    """高さごとの充填率(試料×SAP種ごと、段階ごとに 3 本の平均)と、すき間の大きさの分布の図。"""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    out_root = os.path.join(L.BASE, "results", "sapvol")
    summ = {}
    with open(os.path.join(out_root, "summary_by_scan.csv"), encoding="utf-8-sig") as f:
        for r in csv.DictReader(f):
            summ[r["scan"]] = r
    with open(os.path.join(out_root, "volume_change.csv"), encoding="utf-8-sig") as f:
        steps = {r["scan"]: r["step"] for r in csv.DictReader(f)}
    colors = {"0cm #1": "#2a78d6", "200cm": "#eb6834", "0cm #2": "#1baf7a", "0cm #3": "#eda100"}
    ink, ink2, grid = "#2b2b29", "#6b6a64", "#e4e3de"
    groups = sorted({r["group"] for r in summ.values()})
    fig, axes = plt.subplots(1, len(groups), figsize=(12, 4.6), sharex=True, dpi=150)
    for ax, g in zip(axes, groups):
        for scan, r in sorted(summ.items(), key=lambda t: t[1]["date"]):
            if r["group"] != g:
                continue
            p = os.path.join(OUT, f"profile_{scan}.csv")
            if not os.path.exists(p):
                continue
            with open(p, encoding="utf-8-sig") as f:
                rows = list(csv.DictReader(f))
            d = np.array([float(x["depth_mm"]) for x in rows])
            fills = np.array([[float(x[k]) if x[k] != "" else np.nan for k in x if k.endswith("_fill_pct")] for x in rows])
            m = np.nanmean(fills, axis=1)
            st = steps.get(scan, "")
            ax.plot(m, d, color=colors.get(st, ink2), linewidth=2, label=st)
        ax.invert_yaxis()
        ax.set_title(g, fontsize=9, color=ink, loc="left")
        ax.set_xlabel("Fill (% of region)", fontsize=8, color=ink2)
        ax.grid(color=grid, linewidth=0.8); ax.set_axisbelow(True)
        ax.tick_params(colors=ink2, labelsize=8)
        for s_ in ("top", "right"):
            ax.spines[s_].set_visible(False)
        ax.legend(fontsize=7, frameon=False, loc="lower left")
    axes[0].set_ylabel("Depth below lid underside (mm)", fontsize=8, color=ink2)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "fill_profile.png"))
    plt.close(fig)
    # すき間の大きさ
    fig, ax = plt.subplots(figsize=(6.4, 4.2), dpi=150)
    pal = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100"]
    i = 0
    for scan in sorted(summ):
        p = os.path.join(OUT, f"pores_{scan}.csv")
        if not os.path.exists(p):
            continue
        with open(p, encoding="utf-8-sig") as f:
            rows = list(csv.DictReader(f))
        keys = [k for k in rows[0] if k.startswith("r") and k.endswith("um")]
        rad = np.array([int(k[1:-2]) for k in keys])
        frac = np.array([[float(x[k]) for k in keys] for x in rows]).mean(axis=0)
        ax.plot(2 * rad / 1000, 100 * frac, marker="o", markersize=5, color=pal[i % 4], linewidth=2,
                label=f"{summ[scan]['group']} {steps.get(scan, '')}")
        i += 1
    ax.set_xscale("log")
    ax.set_xlabel("Pore diameter d (mm, inscribed sphere)", fontsize=8, color=ink2)
    ax.set_ylabel("Air in pores wider than d (%)", fontsize=8, color=ink2)
    ax.grid(color=grid, linewidth=0.8); ax.set_axisbelow(True)
    ax.tick_params(colors=ink2, labelsize=8)
    for s_ in ("top", "right"):
        ax.spines[s_].set_visible(False)
    ax.legend(fontsize=7, frameon=False)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "pore_size.png"))
    plt.close(fig)


def main():
    args = sys.argv[1:]
    if "--plot" in args:
        plot_all()
        return
    pore_scans = set(args[args.index("--pores") + 1:]) if "--pores" in args else set()
    scans = sorted(f[:-5] for f in os.listdir(L.PARAM_DIR) if f.endswith(".json"))
    for s in scans:
        try:
            run(s, s in pore_scans)
        except Exception as e:
            import traceback
            traceback.print_exc()
            print(f"[error] {s}: {e}", file=sys.stderr, flush=True)


if __name__ == "__main__":
    main()
