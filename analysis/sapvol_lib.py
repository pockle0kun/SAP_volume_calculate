"""SAP単体カラム(3本同時スキャン)の体積計算 共通関数.

座標の約束:
  z = スライス番号(0 = 一番上)。x, y = 元解像度のピクセル。
  カラムごとの切り出し画像は、中心 (cx, cy) から ±H ピクセルの正方形。
  蓋の上面は平面 z = a*dx + b*dy + c (dx, dy は中心からの距離 px)。
"""
import csv
import glob
import os
import re

import numpy as np
import tifffile
from scipy import ndimage as ndi

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TIFF_DIR = os.path.join(BASE, "VOX_tiff")
BIN4_DIR = os.path.join(BASE, "work", "bin4")
PARAM_DIR = os.path.join(BASE, "params", "sapvol")
WORK_DIR = os.path.join(BASE, "work", "sapvol")
COND_CSV = os.path.join(BASE, "params", "scan_conditions.csv")

# 既定値(設定ファイルで上書きできる)
DEFAULTS = dict(
    voxel_um=28.0,
    tube_wall_mm=2.09,       # アクリル管の厚さ。ゲルが壁から離れた6本で実測 2.07-2.13 mm(内径 9.89-9.98 mm)
    lid_thickness_mm=2.06,   # PLA蓋の厚さ。設計 2.0 mm、CTで実測(蓋の下が空気の7本: 2.05-2.09、中央値 2.06)
    opening_radius_um=114.0, # SAPに付いていない細い水膜・小さな水たまりを除く
    smooth_sigma_vox=1.0,    # しきい値の前のガウシアン(ノイズ対策)
    mesh_thickness_mm=0.06,  # メッシュの厚さ(仮定)。台座の上面からこれだけ上で切る
)


def slice_files(scan):
    return sorted(glob.glob(os.path.join(TIFF_DIR, scan, "*.tif")))


def conditions():
    with open(COND_CSV, encoding="utf-8-sig") as f:
        return {r["FileKey"]: r for r in csv.DictReader(f)}


def sample_name(scan, marker):
    """例: 20261106_013224_pH8_IS200_0cm_EFP_ring"""
    key = scan.split("_", 1)[1]
    r = conditions().get(key)
    if r is None:
        return f"{key}_UNKNOWN_{marker}"
    ph = re.search(r"pH[\d.]+", r["SampleName"]).group(0)
    is_ = re.search(r"IS[\d.]+", r["SampleName"]).group(0)
    series = r["Condition"].split("_")[-1]  # EFP / ZEB / EFP2 / ZEB3 ...
    return f"{key}_{ph}_{is_}_{r['Head']}_{series}_{marker}"


def read_crops(scan, cols, H, z0, z1):
    """z0..z1-1 のスライスを読み、カラムごとに切り出して uint16 配列のリストで返す。"""
    fs = slice_files(scan)[z0:z1]
    out = [np.zeros((len(fs), 2 * H, 2 * H), np.uint16) for _ in cols]
    for i, f in enumerate(fs):
        sl = tifffile.imread(f)
        for k, c in enumerate(cols):
            cx, cy = c["cx"], c["cy"]
            ys, xs = slice(max(0, cy - H), cy + H), slice(max(0, cx - H), cx + H)
            part = sl[ys, xs]
            oy, ox = ys.start - (cy - H), xs.start - (cx - H)
            out[k][i, oy:oy + part.shape[0], ox:ox + part.shape[1]] = part
    return out


def radial_grid(H):
    yy, xx = np.mgrid[-H:H, -H:H].astype(np.float32)
    return xx, yy, np.hypot(xx, yy)


def lid_top(c, xx, yy):
    a, b, cc = c["lid_plane"]
    return a * xx + b * yy + cc


def opening_edt(mask, r):
    """球の構造要素によるオープニング(距離変換で計算)。"""
    er = ndi.distance_transform_edt(mask) > r
    return ndi.distance_transform_edt(~er) <= r
