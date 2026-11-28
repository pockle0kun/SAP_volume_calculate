"""SAP体積の計測(元解像度). params/sapvol/<scan>.json を読むだけで、値は決めない.

カラムごとに、次の範囲の明るいボクセルを数える:
  - 管の内側      : 中心から r_in_px 以内(管壁の外、管とリングの間の水は入らない)
  - 蓋の下        : 蓋の上面の平面 + カラムごとの蓋の厚さ(下面を直接測れたらその値) より下(蓋と、蓋の上の水は入らない)
  - メッシュの上  : 台座の上面(カラム内で ゲル→台座 の中間値の平面) - mesh_thickness_mm より上
  - 明るい        : gaussian(smooth_sigma_vox) > threshold(ISO-50)
  - オープニング  : 半径 opening_radius_um の球で開く(SAPに付いていない細い水膜・小さな水たまりを除く)

使い方: python sapvol_measure.py [スキャン名 ...]  (省略すると params/sapvol の全部)
出力:   results/sapvol/per_scan/<scan>.csv(1本ごと)、それをまとめた sap_volumes.csv、sapvol_log.txt、<scan>_measure.png
        計測済みのスキャンは飛ばす(--redo で全部やり直す)
"""
import csv
import datetime
import json
import os
import sys
import time

import numpy as np
from PIL import Image, ImageDraw
from scipy import ndimage as ndi

import sapvol_lib as L

VERSION = "1.0 (2026-11-28)"
CHUNK = 96
OUT_DIR = os.path.join(L.BASE, "results", "sapvol")
PER_SCAN_DIR = os.path.join(OUT_DIR, "per_scan")


def bottom_full(c, xx, yy, nz, mesh_vox):
    """メッシュの上面 = 台座の上面(ゲル→台座の中間値の平面) - メッシュの厚さ。見つからなければ再構成の下端。"""
    if not c.get("bottom_plane"):
        return np.full(xx.shape, float(nz), np.float32)
    a, b, cc = c["bottom_plane"]
    return a * (xx + c["cx"]) + b * (yy + c["cy"]) + cc - mesh_vox


def measure(scan, rows, log):
    t0 = time.time()
    cfg = json.load(open(os.path.join(L.PARAM_DIR, f"{scan}.json"), encoding="utf-8"))
    # マーカーは目視で確定した表 params/sapvol/markers.csv を優先する(自動判定は marker_auto に残る)
    mfile = os.path.join(L.PARAM_DIR, "markers.csv")
    if os.path.exists(mfile):
        with open(mfile, encoding="utf-8-sig") as f:
            mt = {(r["scan"], int(r["column"])): r for r in csv.DictReader(f)}
        for c in cfg["columns"]:
            r = mt.get((scan, c["index"]))
            if r:
                c["marker"] = r["marker"]
                c["marker_status"] = r["status"]
                c["name"] = L.sample_name(scan, r["marker"])
    P = cfg["params"]
    vx = P["voxel_um"] / 1000.0
    vox_mm3 = vx ** 3
    H = cfg["crop_half_px"]
    nz = cfg["n_slices"]
    thr = cfg["threshold"]
    r_open = P["opening_radius_um"] / P["voxel_um"]
    pad = int(np.ceil(2 * r_open)) + 4
    xx, yy, rr = L.radial_grid(H)
    cols = cfg["columns"]
    geo = []
    for c in cols:
        zbot_lid = L.lid_top(c, xx, yy) + c["lid_thickness_mm"] / vx
        zmesh = bottom_full(c, xx, yy, nz, P["mesh_thickness_mm"] / vx)
        inside = rr < c["r_in_px"]
        geo.append((zbot_lid, zmesh, inside))
    za = int(np.floor(min(g[0][g[2]].min() for g in geo)))
    zb = int(np.ceil(max(g[1][g[2]].max() for g in geo))) + 1
    za, zb = max(0, za), min(nz, zb)
    acc = [dict(region=0, bright=0, opened=0) for _ in cols]
    qc = [dict(xz=[], yz=[]) for _ in cols]
    for s in range(za, zb, CHUNK):
        e = min(zb, s + CHUNK)
        rs, re_ = max(0, s - pad), min(nz, e + pad)
        crops = L.read_crops(scan, cols, H, rs, re_)
        zi = np.arange(rs, re_, dtype=np.float32)[:, None, None]
        for k, c in enumerate(cols):
            zbot_lid, zmesh, inside = geo[k]
            g = ndi.gaussian_filter(crops[k].astype(np.float32), P["smooth_sigma_vox"])
            region = (zi > zbot_lid) & (zi < zmesh) & inside
            bright = (g > thr) & region
            opened = L.opening_edt(bright, r_open) & region
            core = slice(s - rs, s - rs + (e - s))
            acc[k]["region"] += int(region[core].sum())
            acc[k]["bright"] += int(bright[core].sum())
            acc[k]["opened"] += int(opened[core].sum())
            for name, sec_g, sec_m, sec_b in (("xz", g[core, H, :], opened[core, H, :], region[core, H, :]),
                                              ("yz", g[core, :, H], opened[core, :, H], region[core, :, H])):
                qc[k][name].append((sec_g, sec_m, sec_b))
        del crops
    when = datetime.datetime.now().isoformat(timespec="seconds")
    cond = L.conditions().get(scan.split("_", 1)[1], {})
    for k, c in enumerate(cols):
        a = acc[k]
        row = dict(
            name=c["name"], scan=scan, column=k, marker=c["marker"], marker_status=c.get("marker_status", "auto"), marker_auto=c["marker_auto"],
            condition=cond.get("Condition", ""), sample=cond.get("SampleName", ""), head=cond.get("Head", ""),
            sap=cond.get("SAP", ""), uA=cond.get("uA", ""),
            sap_volume_mm3=round(a["opened"] * vox_mm3, 2),
            bright_before_opening_mm3=round(a["bright"] * vox_mm3, 2),
            removed_by_opening_mm3=round((a["bright"] - a["opened"]) * vox_mm3, 2),
            region_mm3=round(a["region"] * vox_mm3, 2),
            not_bright_in_region_mm3=round((a["region"] - a["bright"]) * vox_mm3, 2),
            r_in_mm=round(c["r_in_px"] * vx, 3),
            lid_bottom_z_center=round(c["lid_plane"][2] + c["lid_thickness_mm"] / vx, 1),
            bottom_source=c.get("bottom_source", ""), bottom_z_centre=c.get("bottom_z_centre", nz),
            bottom_area_frac=c.get("bottom_area_frac", ""), mesh_thickness_mm=P["mesh_thickness_mm"],
            height_mm_center=round(((c.get("bottom_z_centre", nz) - P["mesh_thickness_mm"] / vx) - (c["lid_plane"][2] + c["lid_thickness_mm"] / vx)) * vx, 3),
            threshold=round(thr, 1), gel_ref=round(cfg["gel_ref"], 1), air_ref=round(cfg["air_ref"], 1),
            opening_radius_um=P["opening_radius_um"], lid_thickness_mm=round(c["lid_thickness_mm"], 4), lid_bottom_source=c.get("lid_bottom_source", ""),
            voxel_um=P["voxel_um"], script=f"sapvol_measure.py {VERSION}", measured=when)
        rows.append(row)
        log.write(f"{when} {scan} c{k} {c['name']}: SAP {row['sap_volume_mm3']} mm3 "
                  f"(bright {row['bright_before_opening_mm3']}, opening removed {row['removed_by_opening_mm3']}, "
                  f"region {row['region_mm3']}, thr {thr:.0f})\n")
    # 1本終わるごとに保存する(途中で止めても結果が残る)
    write_csv(os.path.join(PER_SCAN_DIR, f"{scan}.csv"), rows[-len(cols):])
    log.flush()
    qc_image(scan, cols, qc, os.path.join(OUT_DIR, f"{scan}_measure.png"))
    print(f"[done] {scan}: " + ", ".join(f"c{k} {r['marker']} {r['sap_volume_mm3']:.0f} mm3" for k, r in enumerate(rows[-3:]))
          + f"  {time.time() - t0:.0f}s", flush=True)


def qc_image(scan, cols, qc, path):
    tiles = []
    for k, c in enumerate(cols):
        for name in ("xz", "yz"):
            g = np.concatenate([x[0] for x in qc[k][name]])
            m = np.concatenate([x[1] for x in qc[k][name]])
            b = np.concatenate([x[2] for x in qc[k][name]])
            lo, hi = np.percentile(g, [1, 99.7])
            a = np.clip((g - lo) / (hi - lo) * 255, 0, 255).astype(np.uint8)
            rgb = np.stack([a, a, a], -1).astype(np.float32)
            edge = m & ~ndi.binary_erosion(m, iterations=2)
            redge = b & ~ndi.binary_erosion(b, iterations=2)
            rgb[m] = rgb[m] * 0.75 + np.array([0, 90, 0]) * 0.25
            rgb[edge] = (0, 255, 0)
            rgb[redge] = (255, 0, 255)
            im = Image.fromarray(rgb.astype(np.uint8))
            im = im.resize((im.width // 2, im.height // 2))
            t = Image.new("RGB", (im.width, im.height + 14), (20, 20, 20))
            t.paste(im, (0, 14))
            ImageDraw.Draw(t).text((2, 1), f"c{k} {c['marker']} {name}", fill=(255, 255, 255))
            tiles.append(t)
    W = sum(t.width for t in tiles[:2]) + 10
    rows = [tiles[i:i + 2] for i in range(0, len(tiles), 2)]
    Ht = max(t.height for t in tiles)
    M = Image.new("RGB", (W * 3 + 20, Ht + 16), (20, 20, 20))
    for k, pair in enumerate(rows):
        x = k * (W + 10)
        for t in pair:
            M.paste(t, (x, 16)); x += t.width + 5
    ImageDraw.Draw(M).text((2, 2), f"{scan}  green=SAP (after opening), magenta=counting region (tube/lid/mesh)", fill=(255, 255, 255))
    M.save(path)


def write_csv(path, rows):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8-sig") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader(); w.writerows(rows)


def combine(all_scans):
    """per_scan/*.csv をまとめて sap_volumes.csv にする。マーカー名は markers.csv の最新の値に合わせる。"""
    mfile = os.path.join(L.PARAM_DIR, "markers.csv")
    mt = {}
    if os.path.exists(mfile):
        with open(mfile, encoding="utf-8-sig") as f:
            mt = {(r["scan"], int(r["column"])): r for r in csv.DictReader(f)}
    rows = []
    for s in all_scans:
        p = os.path.join(PER_SCAN_DIR, f"{s}.csv")
        if not os.path.exists(p):
            continue
        with open(p, encoding="utf-8-sig") as f:
            for r in csv.DictReader(f):
                m = mt.get((s, int(r["column"])))
                if m:
                    r["marker"], r["marker_status"] = m["marker"], m["status"]
                    r["name"] = L.sample_name(s, m["marker"])
                rows.append(r)
    if rows:
        write_csv(os.path.join(OUT_DIR, "sap_volumes.csv"), rows)
        print(f"wrote {os.path.join(OUT_DIR, 'sap_volumes.csv')} ({len(rows)} columns)", flush=True)


def main():
    """使い方: python sapvol_measure.py [スキャン名 ...] [--redo]
    計測済み(per_scan/<scan>.csv が設定ファイルより新しい)のスキャンは飛ばす。--redo で全部やり直す。"""
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    redo = "--redo" in sys.argv
    all_scans = sorted(f[:-5] for f in os.listdir(L.PARAM_DIR) if f.endswith(".json"))
    scans = args or all_scans
    os.makedirs(OUT_DIR, exist_ok=True)
    rows = []
    with open(os.path.join(OUT_DIR, "sapvol_log.txt"), "a", encoding="utf-8") as log:
        log.write(f"==== run {datetime.datetime.now().isoformat(timespec='seconds')} sapvol_measure.py {VERSION} scans={scans}\n")
        log.flush()
        for s in scans:
            done = os.path.join(PER_SCAN_DIR, f"{s}.csv")
            cfgp = os.path.join(L.PARAM_DIR, f"{s}.json")
            if not redo and os.path.exists(done) and os.path.getmtime(done) > os.path.getmtime(cfgp):
                print(f"[skip] {s}: 計測済み ({done})", flush=True)
                continue
            try:
                measure(s, rows, log)
            except Exception as e:
                import traceback
                traceback.print_exc()
                print(f"[error] {s}: {e}", file=sys.stderr, flush=True)
    combine(all_scans)


if __name__ == "__main__":
    main()
