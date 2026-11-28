"""SAP体積のまとめ: 条件ごとの平均・ばらつき、0cm → 200cm → 0cm(再吸水)の体積変化率、要確認の一覧、図.

入力:
  results/sapvol/sap_volumes.csv      (sapvol_measure.py の結果)
  params/scan_conditions.csv          (スキャン → 試料・水頭・SAP種・撮影日時)
  params/sapvol/replicates.csv        (カラム → 反復(マーカー)。目視 / 消去法で推定 / 不明)
  params/sapvol/<scan>.json           (蓋・下端・内径をどう決めたか)
出力(results/sapvol/):
  summary_by_scan.csv     スキャンごとの平均・SD・CV
  volume_change.csv       最初の 0cm に対する変化率(平均どうし、反復ごと)と、1つ前に対する変化率
  replicate_table.csv     反復ごとの体積と変化率(横に並べた表)
  flags.csv               要確認のカラム
  columns_detail.csv      カラムごとの体積・数えた範囲・SAPの高さ(蓋の下面〜台座)・充填率(体積/範囲)
  volume_by_step.png      体積の推移(試料×SAP種ごと)
  volume_ratio.png        最初の 0cm に対する体積比(%)
"""
import csv
import json
import os
from collections import defaultdict

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import sapvol_lib as L

OUT = os.path.join(L.BASE, "results", "sapvol")
COLORS = {"ring": "#2a78d6", "card": "#eb6834", "rubber": "#1baf7a", "none": "#eda100"}
MARKERS = {"ring": "o", "card": "s", "rubber": "^", "none": "D"}
INK, INK2, GRID = "#2b2b29", "#6b6a64", "#e4e3de"


def read_csv(p):
    with open(p, encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


def write_csv(p, rows):
    with open(p, "w", newline="", encoding="utf-8-sig") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader(); w.writerows(rows)


def main(vol_csv=None, out_dir=None):
    global OUT
    if out_dir:
        OUT = out_dir
        os.makedirs(OUT, exist_ok=True)
    vols = read_csv(vol_csv or os.path.join(OUT, "sap_volumes.csv"))
    cond = L.conditions()
    rep = {(r["scan"], int(r["column"])): r for r in read_csv(os.path.join(L.PARAM_DIR, "replicates.csv"))}
    # ---- カラムごとの表
    cols = []
    flags = []
    for v in vols:
        scan, k = v["scan"], int(v["column"])
        c = cond[scan.split("_", 1)[1]]
        cfg = json.load(open(os.path.join(L.PARAM_DIR, f"{scan}.json"), encoding="utf-8"))
        cc = cfg["columns"][k]
        r = rep.get((scan, k), {"replicate": "unknown", "basis": "unknown", "note": ""})
        group = f"{c['SampleName'].replace('_SAP', '')}_{c['SAP']}"
        vx = cfg["params"]["voxel_um"] / 1000.0
        z_lid = cc["lid_plane"][2] + cc["lid_thickness_mm"] / vx
        z_bot = min(cc.get("bottom_z_centre") or cfg["n_slices"], cfg["n_slices"]) - cfg["params"]["mesh_thickness_mm"] / vx
        region = float(v["region_mm3"])
        row = dict(group=group, scan=scan, column=k, condition=c["Condition"], head=c["Head"],
                   date=c["DateOfScan"], uA=c["uA"], replicate=r["replicate"], basis=r["basis"],
                   volume_mm3=float(v["sap_volume_mm3"]), region_mm3=region,
                   height_mm=round((z_bot - z_lid) * vx, 2),
                   fill_pct=round(100 * float(v["sap_volume_mm3"]) / region, 1) if region > 0 else "",
                   name=v["name"])
        cols.append(row)
        f = []
        if cc.get("lid_bottom_source", "") != "measured":
            f.append(f"lid thickness {cc.get('lid_bottom_source')} ({cc['lid_thickness_mm']:.3f} mm)")
        if cc.get("bottom_source", "") != "measured":
            f.append(f"bottom {cc.get('bottom_source')}")
        if cc.get("r_in_source", "") == "default_CHECK":
            f.append("inner radius default 9.95 mm")
        if r["basis"] != "visual":
            f.append(f"replicate {r['basis']}: {r['note']}")
        if f:
            flags.append(dict(scan=scan, column=k, replicate=r["replicate"], volume_mm3=row["volume_mm3"], issues=" / ".join(f)))
    # ---- スキャンごと
    by_scan = defaultdict(list)
    for r in cols:
        by_scan[r["scan"]].append(r)
    groups = defaultdict(list)  # group -> [scan rows in time order]
    summary = []
    for scan, rs in by_scan.items():
        v = np.array([r["volume_mm3"] for r in rs])
        s = dict(group=rs[0]["group"], scan=scan, condition=rs[0]["condition"], head=rs[0]["head"],
                 date=rs[0]["date"], uA=rs[0]["uA"], n=len(v), mean_mm3=round(v.mean(), 1),
                 sd_mm3=round(v.std(ddof=1), 1), cv_pct=round(100 * v.std(ddof=1) / v.mean(), 1),
                 min_mm3=round(v.min(), 1), max_mm3=round(v.max(), 1),
                 height_mm_mean=round(float(np.mean([r["height_mm"] for r in rs])), 2),
                 fill_pct_mean=round(float(np.mean([r["fill_pct"] for r in rs if r["fill_pct"] != ""])), 1) if any(r["fill_pct"] != "" for r in rs) else "")
        summary.append(s)
        groups[s["group"]].append(s)
    for g in groups:
        groups[g].sort(key=lambda s: s["date"])
        n0 = 0
        for i, s in enumerate(groups[g]):
            if s["head"] == "0cm":
                n0 += 1
                s["step"] = f"0cm #{n0}"
            else:
                s["step"] = s["head"]
            s["order"] = i
    summary.sort(key=lambda s: (s["group"], s["order"]))
    write_csv(os.path.join(OUT, "summary_by_scan.csv"), summary)
    # ---- 変化率
    change, wide = [], []
    for g, ss in groups.items():
        base = ss[0]
        vb = {r["replicate"]: r for r in by_scan[base["scan"]] if r["replicate"] != "unknown"}
        reps = sorted({r["replicate"] for s in ss for r in by_scan[s["scan"]] if r["replicate"] != "unknown"})
        for i, s in enumerate(ss):
            prev = ss[i - 1] if i else None
            vr = {r["replicate"]: r for r in by_scan[s["scan"]] if r["replicate"] != "unknown"}
            ratios = [vr[k]["volume_mm3"] / vb[k]["volume_mm3"] for k in vr if k in vb]
            inferred = sum(1 for k in vr if k in vb and (vr[k]["basis"] != "visual" or vb[k]["basis"] != "visual"))
            row = dict(group=g, step=s["step"], scan=s["scan"], head=s["head"], mean_mm3=s["mean_mm3"],
                       ratio_of_means_pct=round(100 * s["mean_mm3"] / base["mean_mm3"], 1),
                       per_replicate_ratio_mean_pct=round(100 * np.mean(ratios), 1) if ratios else "",
                       per_replicate_ratio_sd_pct=round(100 * np.std(ratios, ddof=1), 1) if len(ratios) > 1 else "",
                       n_matched=len(ratios), n_matched_inferred=inferred,
                       vs_previous_step=prev["step"] if prev else "",
                       ratio_vs_previous_pct=round(100 * s["mean_mm3"] / prev["mean_mm3"], 1) if prev else "")
            change.append(row)
        for k in reps:
            w = dict(group=g, replicate=k)
            for s in ss:
                r = next((r for r in by_scan[s["scan"]] if r["replicate"] == k), None)
                w[f"{s['step']}_mm3"] = r["volume_mm3"] if r else ""
                w[f"{s['step']}_basis"] = r["basis"] if r else ""
                b = vb.get(k)
                w[f"{s['step']}_ratio_pct"] = round(100 * r["volume_mm3"] / b["volume_mm3"], 1) if (r and b) else ""
            wide.append(w)
    write_csv(os.path.join(OUT, "volume_change.csv"), change)
    keys = []
    for w in wide:
        for k in w:
            if k not in keys:
                keys.append(k)
    wide = [{k: w.get(k, "") for k in keys} for w in wide]
    write_csv(os.path.join(OUT, "replicate_table.csv"), wide)
    write_csv(os.path.join(OUT, "columns_detail.csv"), cols)
    write_csv(os.path.join(OUT, "flags.csv"), flags if flags else [dict(scan="", column="", replicate="", volume_mm3="", issues="none")])
    plot(groups, by_scan)
    for r in change:
        print(r)


def _style(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(GRID)
    ax.tick_params(colors=INK2, labelsize=8)
    ax.grid(axis="y", color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)


def _place_labels(ax, labels):
    """直接ラベルが重ならないよう、同じ x の中で縦に押し広げる。"""
    lo, hi = ax.get_ylim()
    gap = 0.05 * (hi - lo)
    by_x = defaultdict(list)
    for x, y, k in labels:
        by_x[x].append([y, k])
    for x, items in by_x.items():
        items.sort()
        for i in range(1, len(items)):
            if items[i][0] - items[i - 1][0] < gap:
                items[i][0] = items[i - 1][0] + gap
        for (y_lab, k), (x0, y0, k0) in zip(items, sorted([l for l in labels if l[0] == x], key=lambda t: t[1])):
            ax.annotate(k, (x0, y0), xytext=(x0 + 0.08, y_lab), textcoords="data", va="center",
                        fontsize=8, color=INK)


def plot(groups, by_scan):
    order = sorted(groups)
    for kind in ("volume", "ratio"):
        fig, axes = plt.subplots(2, 2, figsize=(10, 7.2), sharey=True, dpi=150)
        pending = []
        for ax, g in zip(axes.flat, order):
            ss = groups[g]
            base = {r["replicate"]: r["volume_mm3"] for r in by_scan[ss[0]["scan"]]}
            reps = sorted({r["replicate"] for s in ss for r in by_scan[s["scan"]]} - {"unknown"},
                          key=lambda k: list(COLORS).index(k))
            labels = []
            for k in reps:
                xs, ys, hollow = [], [], []
                for i, s in enumerate(ss):
                    r = next((r for r in by_scan[s["scan"]] if r["replicate"] == k), None)
                    if r is None:
                        continue
                    y = r["volume_mm3"] if kind == "volume" else (100 * r["volume_mm3"] / base[k] if k in base else None)
                    if y is None:
                        continue
                    xs.append(i); ys.append(y); hollow.append(r["basis"] != "visual")
                ax.plot(xs, ys, color=COLORS[k], linewidth=2, zorder=2)
                for x, y, h in zip(xs, ys, hollow):
                    ax.plot(x, y, marker=MARKERS[k], markersize=8, color=COLORS[k],
                            markerfacecolor="white" if h else COLORS[k], markeredgewidth=1.6, zorder=3)
                if xs:
                    labels.append((xs[-1], ys[-1], k))
            if kind == "volume":  # 不明の反復は点だけ
                for i, s in enumerate(ss):
                    for r in by_scan[s["scan"]]:
                        if r["replicate"] == "unknown":
                            ax.plot(i, r["volume_mm3"], marker="x", markersize=7, color=INK2, zorder=3)
            means = [s["mean_mm3"] if kind == "volume" else 100 * s["mean_mm3"] / ss[0]["mean_mm3"] for s in ss]
            ax.plot(range(len(ss)), means, color=INK, linewidth=1, linestyle=(0, (4, 3)), zorder=1)
            if kind == "ratio":
                ax.axhline(100, color=INK2, linewidth=0.8)
            pending.append((ax, labels))
            ax.set_xticks(range(len(ss)))
            ax.set_xticklabels([f"{s['step']}\n{s['date'][5:10]}" for s in ss], fontsize=8, color=INK2)
            ax.set_xlim(-0.3, len(ss) - 0.4)
            ax.set_title(g, fontsize=10, color=INK, loc="left")
            _style(ax)
        for ax, labels in pending:  # 共有の縦軸が決まってから直接ラベルを置く
            _place_labels(ax, labels)
        ylabel = "SAP volume (mm³)" if kind == "volume" else "Volume vs first 0 cm (%)"
        for ax in axes[:, 0]:
            ax.set_ylabel(ylabel, fontsize=9, color=INK2)
        handles = [plt.Line2D([], [], color=COLORS[k], marker=MARKERS[k], linewidth=2, label=k) for k in COLORS]
        handles += [plt.Line2D([], [], color=INK, linestyle=(0, (4, 3)), linewidth=1, label="mean of 3"),
                    plt.Line2D([], [], color=INK2, marker="o", markerfacecolor="white", linewidth=0, label="replicate inferred")]
        if kind == "volume":
            handles.append(plt.Line2D([], [], color=INK2, marker="x", linewidth=0, label="replicate unknown"))
        fig.legend(handles=handles, loc="upper center", ncol=len(handles), frameon=False, fontsize=8)
        fig.tight_layout(rect=(0, 0, 1, 0.95))
        fig.savefig(os.path.join(OUT, f"volume_by_step.png" if kind == "volume" else "volume_ratio.png"))
        plt.close(fig)


if __name__ == "__main__":
    import sys
    # 使い方: python sapvol_summary.py [体積CSV] [出力フォルダ]   (省略時は results/sapvol)
    main(*(sys.argv[1:3]))
