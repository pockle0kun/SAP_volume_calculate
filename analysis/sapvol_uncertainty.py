"""SAP体積の不確かさの見積もり(sapvol_sensitivity.py の結果から).

それぞれの仮定について「どれだけ迷いがあるか(幅)」×「その仮定を動かしたときの体積の変わり方」で ±mm³ を出し、
二乗和の平方根で合計する。幅は実測から決めたもの:
  蓋の厚さ   ±0.03 mm  (蓋の下面を直接測れた 26 本: 平均 2.065, SD 0.020, 範囲 2.03-2.10 mm)
  内径       ±0.04 mm  (壁から離れたゲルで測った 6 本: 平均 9.956, SD 0.035, 範囲 9.90-10.01 mm)
  下端       ±(ゲル→台座 の 25%→50%, 50%→75% を横切る高さの差の平均)
  メッシュ   ±0.03 mm  (厚さ 0.06 mm は仮定。0〜0.06 mm の幅の半分)
  しきい値   ±10%(ゲルと空気の差に対して)
  オープニング 半径 57〜228 µm の幅の半分
出力: results/sapvol/uncertainty.csv
"""
import csv
import glob
import os

import numpy as np

import sapvol_lib as L

OUT = os.path.join(L.BASE, "results", "sapvol")
WIDTH = dict(lid_mm=0.03, r_in_mm=0.04, mesh_mm=0.03, thr_frac=0.1)
SHELL_MM = 0.1


def main():
    rows = []
    for p in sorted(glob.glob(os.path.join(OUT, "sensitivity", "*.csv"))):
        with open(p, encoding="utf-8-sig") as f:
            for r in csv.DictReader(f):
                v0 = float(r["open114_mm3"])
                d_lid = float(r["shell_lid_mm3"]) / SHELL_MM * WIDTH["lid_mm"]
                d_wall = float(r["shell_wall_mm3"]) / SHELL_MM * WIDTH["r_in_mm"]
                per_mm_bottom = float(r["shell_bottom_mm3"]) / SHELL_MM
                # 下端の迷いの幅(片側) = 25%→50% と 50%→75% の高さの差の平均(75% が再構成の外なら 25%→50% だけ)
                z = {f: float(r[f"bottom_z_{f}pct"]) if r[f"bottom_z_{f}pct"] not in ("", "nan") else np.nan for f in (25, 50, 75)}
                halves = [abs(z[50] - z[25]), abs(z[75] - z[50])]
                halves = [h for h in halves if np.isfinite(h)]
                span = float(np.mean(halves)) * 0.028 * 2 if halves else float("nan")
                d_bottom = per_mm_bottom * span / 2 if np.isfinite(span) else float("nan")
                d_mesh = per_mm_bottom * WIDTH["mesh_mm"]
                d_thr = (float(r["thr-0.1_mm3"]) - float(r["thr+0.1_mm3"])) / 2
                d_open = abs(float(r["open57_mm3"]) - float(r["open228_mm3"])) / 2
                parts = [d_lid, d_wall, d_bottom, d_mesh, d_thr, d_open]
                tot = float(np.sqrt(np.nansum(np.square(parts))))
                rows.append(dict(scan=r["scan"], column=r["column"], marker=r["marker"], volume_mm3=round(v0, 1),
                                 lid_mm3=round(d_lid, 1), inner_radius_mm3=round(d_wall, 1),
                                 bottom_mm3=round(d_bottom, 1), bottom_span_mm=span,
                                 mesh_mm3=round(d_mesh, 1), threshold_mm3=round(d_thr, 1), opening_mm3=round(d_open, 1),
                                 total_mm3=round(tot, 1), total_pct=round(100 * tot / v0, 2)))
    if not rows:
        print("no sensitivity results"); return
    with open(os.path.join(OUT, "uncertainty.csv"), "w", newline="", encoding="utf-8-sig") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader(); w.writerows(rows)
    for r in rows:
        print(r)


if __name__ == "__main__":
    main()
