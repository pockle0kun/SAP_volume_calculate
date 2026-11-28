"""SAP体積計算の準備: スキャンごとの設定ファイル params/sapvol/<scan>.json を作る.

1スキャンに3本のカラム。カラムごとに次を自動で求める(あとで手で直せる):
  - 中心と内径   : 縮小画像で管の外面に円を当てはめ、外径 - 管の厚さ(2.0 mm)を内径とする
  - 蓋の上面     : 元解像度で「空気→PLA」の境目に平面を当てはめる(マーカーの分は外れ値として除く)
                   SAPを数えるのは 蓋の上面 + 蓋の厚さ(2.0 mm) より下
  - メッシュの面 : 下端付近の「薄く明るい面」を位置ごと(8x8 px)にたどった高さの地図
                   これより下(SAPに付いていない水)は数えない
  - マーカー     : 蓋の上を上から見た最大値投影で、リング/カード(枚数)/輪ゴム/なし を判定
  - しきい値     : 蓋の上の空気と、カラム中ほどのゲルの値の中間(ISO-50)。スキャンで1つ

使い方: python sapvol_prepare.py [スキャン名 ...]   (省略すると VOX_tiff の全スキャン)
出力:   params/sapvol/<scan>.json, work/sapvol/<scan>_mesh_c<k>.npy, work/sapvol/<scan>_prepare.png
"""
import datetime
import json
import os
import sys
import time

import numpy as np
import tifffile
from PIL import Image, ImageDraw
from scipy import ndimage as ndi
from skimage import filters, measure

import sapvol_lib as L

VERSION = "1.0 (2026-11-28)"
MESH_BLOCK = 8


# ------------------------------------------------------------ カラムの位置
def find_columns(v4, thr):
    frac = (v4 > thr).mean(axis=0)
    m = ndi.binary_opening(frac > 0.5, iterations=3)
    rp = sorted(measure.regionprops(measure.label(m)), key=lambda r: -r.area)[:3]
    nz = v4.shape[0]
    mean_img = v4[nz // 4:3 * nz // 4].mean(axis=0)
    cols = []
    for r in rp:
        cy, cx = r.centroid
        R0 = r.equivalent_diameter_area / 2
        pts = []
        for ang in np.linspace(0, 2 * np.pi, 180, endpoint=False):
            rs = np.arange(R0 - 15, R0 + 12, 0.25)
            xs, ys = cx + rs * np.cos(ang), cy + rs * np.sin(ang)
            ok = (xs >= 0) & (ys >= 0) & (xs < v4.shape[2] - 1) & (ys < v4.shape[1] - 1)
            if ok.sum() < len(rs):
                continue
            p = ndi.map_coordinates(mean_img, [ys, xs], order=1)
            inside, outside = np.median(p[:20]), np.median(p[-12:])
            half = (inside + outside) / 2
            idx = np.flatnonzero((p[:-1] >= half) & (p[1:] < half))
            if len(idx) == 0:
                continue
            i = idx[-1]
            t = (p[i] - half) / (p[i] - p[i + 1])
            rr = rs[i] + t * 0.25
            pts.append((cx + rr * np.cos(ang), cy + rr * np.sin(ang)))
        pts = np.array(pts)
        for _ in range(3):  # 円の当てはめ(外れ値を除いて繰り返す)
            A = np.c_[2 * pts[:, 0], 2 * pts[:, 1], np.ones(len(pts))]
            bb = (pts ** 2).sum(1)
            sx, sy, s = np.linalg.lstsq(A, bb, rcond=None)[0]
            Rf = np.sqrt(s + sx ** 2 + sy ** 2)
            res = np.hypot(pts[:, 0] - sx, pts[:, 1] - sy) - Rf
            keep = np.abs(res) < max(3 * np.median(np.abs(res)), 0.5)
            pts = pts[keep]
        cols.append(dict(cx_b4=float(sx), cy_b4=float(sy), r_out_b4=float(Rf), fit_rms_b4=float(np.sqrt((res[keep] ** 2).mean()))))
    return cols


# ------------------------------------------------------------ 蓋・ピン・マーカー
def analyse_top(g, c, thr, P, z_off):
    """g: 平滑化した上部の切り出し (z, y, x)。z_off: g[0] のスライス番号。"""
    vx = P["voxel_um"] / 1000.0
    H = g.shape[1] // 2
    xx, yy, rr = L.radial_grid(H)
    Rin = c["r_in_px"]
    ann = (rr > 0.4 * Rin) & (rr < 0.8 * Rin)
    prof = np.array([np.median(s[ann]) for s in g])
    above = np.flatnonzero(prof > thr)
    z_l0 = int(above[0])  # 粗い蓋の上面
    # ピン: 蓋の少し上のスライスで中心付近の明るい塊
    radii, cents = [], []
    for z in range(max(0, z_l0 - 40), max(1, z_l0 - 8), 2):
        lab = measure.label(g[z] > thr)
        best = None
        for p in measure.regionprops(lab):
            py, px = p.centroid
            d = np.hypot(px - H, py - H)
            if d < 0.35 * Rin and p.area > 200 and (best is None or d < best[0]):
                best = (d, p)
        if best:
            radii.append(np.sqrt(best[1].area / np.pi))
            cents.append((best[1].centroid[1] - H, best[1].centroid[0] - H))
    if radii:
        pin_r = float(np.percentile(radii, 20))
        pin_x, pin_y = map(float, np.median(np.array(cents), axis=0))
    else:
        pin_r, pin_x, pin_y = 0.0, 0.0, 0.0
    rp = np.hypot(xx - pin_x, yy - pin_y)
    # 蓋の上面: ブロックごとに、蓋を含む明るい連続区間の上端
    pts = []
    step, hb = 12, 3
    zlo, zhi = max(0, z_l0 - 60), min(g.shape[0], z_l0 + 140)
    run = int(1.0 / vx)  # 蓋は 2 mm。上面から 1 mm は途切れず明るいはず(インフィル穴は約 1.2 mm 下)
    for by in range(-H + hb, H - hb, step):
        for bx in range(-H + hb, H - hb, step):
            r_ = np.hypot(bx, by)
            if r_ > Rin - 2.0 / vx or np.hypot(bx - pin_x, by - pin_y) < pin_r + 1.0 / vx:
                continue
            p = g[zlo:zhi, H + by - hb:H + by + hb, H + bx - hb:H + bx + hb].mean(axis=(1, 2))
            b = p >= thr
            ups = np.flatnonzero(~b[:-1] & b[1:]) + 1  # 空気→明るい の位置
            for i in ups:
                if i + run <= len(b) and b[i:i + run].all():
                    t = (thr - p[i - 1]) / (p[i] - p[i - 1])
                    pts.append((bx, by, zlo + i - 1 + t))
                    break
    pts = np.array(pts)
    # RANSAC で平面(カードなど蓋の上に立つもの・空気だまりは外れ値になる)
    rng = np.random.default_rng(0)
    best = None
    for _ in range(800):
        s = pts[rng.choice(len(pts), 3, replace=False)]
        A = np.c_[s[:, 0], s[:, 1], np.ones(3)]
        try:
            cf = np.linalg.solve(A, s[:, 2])
        except np.linalg.LinAlgError:
            continue
        n_in = (np.abs(pts[:, 2] - (cf[0] * pts[:, 0] + cf[1] * pts[:, 1] + cf[2])) < 3.0).sum()
        if best is None or n_in > best[0]:
            best = (n_in, cf)
    coef = best[1]
    for _ in range(3):
        res = pts[:, 2] - (coef[0] * pts[:, 0] + coef[1] * pts[:, 1] + coef[2])
        keep = np.abs(res) < 3.0
        A = np.c_[pts[keep, 0], pts[keep, 1], np.ones(keep.sum())]
        coef = np.linalg.lstsq(A, pts[keep, 2], rcond=None)[0]
    res = pts[:, 2] - (coef[0] * pts[:, 0] + coef[1] * pts[:, 1] + coef[2])
    keep = np.abs(res) < 3.0
    plane = [float(coef[0]), float(coef[1]), float(coef[2] + z_off)]
    lid_rms = float(np.sqrt((res[keep] ** 2).mean()))
    # 蓋の下面を直接さがす: 予想位置(上面+厚さ)の ±0.34 mm で「PLA→すき間」の境目
    # (EFP は蓋との接点がすき間だらけなので点が多くとれる。ZEB でも空気だまりがあればとれる)
    T = P["lid_thickness_mm"] / vx
    bot = []
    for by in range(-H + 3, H - 3, 6):
        for bx in range(-H + 3, H - 3, 6):
            if np.hypot(bx, by) > Rin - 15 or np.hypot(bx - pin_x, by - pin_y) < pin_r + 15:
                continue
            zt_ = coef[0] * bx + coef[1] * by + coef[2]
            i0, i1 = int(zt_ + T - 12), int(zt_ + T + 12)
            if i0 < 1 or i1 + 4 > g.shape[0]:
                continue
            p = g[i0 - 1:i1 + 4, H + by - 2:H + by + 2, H + bx - 2:H + bx + 2].mean(axis=(1, 2))
            dn = np.flatnonzero((p[:-1] >= thr) & (p[1:] < thr))
            for j in dn:
                if (p[j + 1:j + 4] < thr).all():
                    t = (p[j] - thr) / (p[j] - p[j + 1])
                    bot.append(i0 - 1 + j + t - zt_)  # 上面からの深さ(vox)
                    break
    bot = np.array(bot)
    lid_thick = dict(lid_thickness_mm=P["lid_thickness_mm"], lid_bottom_source="default",
                     lid_bottom_points=int(len(bot)))
    if len(bot) >= 20:
        med = np.median(bot)
        inl = bot[np.abs(bot - med) < 2.0]
        t_mm = float(np.mean(inl) * vx)
        lid_thick["lid_thickness_measured_mm"] = t_mm
        lid_thick["lid_bottom_points"] = int(len(inl))
        lid_thick["lid_bottom_sd_um"] = float(np.std(inl) * P["voxel_um"])
        # 点が十分で、実測の範囲(2.06 ± 0.08 mm)に入るときだけ採用する
        if len(inl) >= 50 and abs(t_mm - P["lid_thickness_mm"]) <= 0.08:
            lid_thick["lid_thickness_mm"] = t_mm
            lid_thick["lid_bottom_source"] = "measured"
        else:
            lid_thick["lid_bottom_source"] = "default_CHECK"
    # 空気の参照値(蓋の上 0.3-1.2 mm、ピンと壁際を除く、しきい値未満)
    zt = coef[0] * xx + coef[1] * yy + coef[2]
    zi = np.arange(g.shape[0])[:, None, None]
    region = (zi > zt - 1.2 / vx) & (zi < zt - 0.3 / vx) & (rp > pin_r + 0.5 / vx) & (rr < Rin - 1.0 / vx)
    vals = g[region]
    air = float(np.median(vals[vals < thr])) if (vals < thr).any() else float("nan")
    # マーカー: 蓋の上面より上の最大値投影
    above_lid = zi < zt - 5
    mip = np.where(above_lid, g, 0).max(axis=0)
    mk = (mip > thr) & (rr < Rin - 0.4 / vx) & (rp > pin_r + 0.1 / vx)
    mk = ndi.binary_opening(mk, iterations=1)
    lab = measure.label(mk)
    comps = []
    for p in measure.regionprops(lab):
        area_mm2 = p.area * vx * vx
        if area_mm2 < 1.0:  # 小さなかけら(ノイズ・壁際の縁)は数えない
            continue
        ys, xs = p.coords[:, 0] - H - pin_y, p.coords[:, 1] - H - pin_x
        ang = (np.degrees(np.arctan2(ys, xs)) + 360) % 360
        cover = float(np.unique((ang // 5).astype(int)).size * 5)
        rr_ = np.hypot(xs, ys)
        rmean = float(rr_.mean() * vx)
        pin_mm = pin_r * vx
        ev, evec = np.linalg.eigh(np.cov(np.c_[xs, ys].T))
        elong = float(np.sqrt(ev[1] / max(ev[0], 1e-6)))
        # 主軸に沿った外接長方形をどれだけ埋めているか(まっすぐな板 ~1、曲がった帯は小さい)
        pr = np.c_[xs, ys] @ evec
        fill = float(p.area / max(np.ptp(pr[:, 0]) * np.ptp(pr[:, 1]), 1))
        if cover >= 270 and rr_.min() * vx < pin_mm + 0.6:
            kind = "ring"          # ピンに巻いたテープ
        elif cover < 270 and rr_.max() * vx < pin_mm + 0.8:
            kind = "pin_edge"      # ピンの縁の一部(数えない)
        elif elong >= 2.5 and fill >= 0.6:
            kind = "card"          # まっすぐな板
        elif elong >= 2.5 or (cover >= 60 and rmean >= 0.6 * Rin * vx):
            kind = "rubber"        # 曲がった帯・壁沿いの弧
        else:
            kind = "other"
        comps.append(dict(kind=kind, area_mm2=round(area_mm2, 2), r_mm=round(rmean, 2),
                          cover_deg=cover, elong=round(elong, 1), fill=round(fill, 2)))
    kinds = [x["kind"] for x in comps if x["kind"] != "pin_edge"]
    if not kinds:
        label = "none"
    elif set(kinds) == {"card"}:
        label = f"card{len(kinds)}"
    elif set(kinds) == {"ring"}:
        label = "ring"
    elif set(kinds) == {"rubber"}:
        label = "rubber"
    else:
        label = "CHECK_" + "+".join(sorted(set(kinds)))
    return dict(lid_plane=plane, lid_fit_rms_vox=lid_rms, lid_fit_points=int(keep.sum()),
                lid_fit_inlier_frac=round(float(keep.mean()), 3), **lid_thick,
                pin=dict(dx=pin_x, dy=pin_y, r_px=pin_r), air_ref=air,
                marker_auto=label, marker=label, marker_components=comps), mip, mk


# ------------------------------------------------------------ メッシュ
def analyse_pedestal(scan, nz, cols, air, P):
    """台座の上面 z = a*x + b*y + c(元解像度の全体座標)。
    カラム(外径 + 4.5 mm、外側のリングを含む)から離れた所を 16x16 px のブロックに分け、
    下端 6 mm の高さ方向の値で「空気→台座」の最後の上がり目をとって、RANSAC で平面にする。"""
    vx = P["voxel_um"] / 1000.0
    B = 16
    fs = L.slice_files(scan)
    zb = max(0, nz - int(6.0 / vx))
    blocks = []
    for f in fs[zb:nz]:
        sl = tifffile.imread(f).astype(np.float32)
        ny, nx = sl.shape
        sl = sl[:ny // B * B, :nx // B * B]
        blocks.append(sl.reshape(ny // B, B, nx // B, B).mean(axis=(1, 3)))
    bl = ndi.gaussian_filter1d(np.array(blocks), 1.5, axis=0)  # (z, by, bx)
    nby, nbx = bl.shape[1:]
    yb, xb = (np.mgrid[:nby, :nbx] + 0.5) * B
    ok = np.hypot(xb - nx / 2, yb - ny / 2) < min(nx, ny) / 2 - 1.0 / vx
    for c in cols:
        ok &= np.hypot(xb - c["cx"], yb - c["cy"]) > c["r_out_px"] + 4.5 / vx
    bottom = bl[-3:].mean(axis=0)[ok]
    level = float(np.median(bottom))
    info = dict(source="none", level=level, air=air, block_px=B, outside_blocks=int(ok.sum()))
    if level - air < 300 or ok.sum() < 30:
        return info  # 台座が写っていない → 再構成の下端を使う
    t = (air + level) / 2
    pts = []
    for j, i in zip(*np.nonzero(ok)):
        p = bl[:, j, i]
        b = p >= t
        if not b[-1]:
            continue
        k = len(b) - 1
        while k > 0 and b[k - 1]:
            k -= 1  # 下からたどって、台座が続く区間の上端
        if k == 0 or len(b) - k < 4:
            continue
        fr = (t - p[k - 1]) / (p[k] - p[k - 1])
        pts.append((xb[j, i], yb[j, i], zb + k - 1 + fr))
    pts = np.array(pts)
    info["n_candidates"] = int(len(pts))
    if len(pts) < 20:
        return info
    rng = np.random.default_rng(0)
    best = None
    for _ in range(1000):
        s = pts[rng.choice(len(pts), 3, replace=False)]
        try:
            cf = np.linalg.solve(np.c_[s[:, 0], s[:, 1], np.ones(3)], s[:, 2])
        except np.linalg.LinAlgError:
            continue
        n_in = (np.abs(pts[:, 2] - (cf[0] * pts[:, 0] + cf[1] * pts[:, 1] + cf[2])) < 2.0).sum()
        if best is None or n_in > best[0]:
            best = (n_in, cf)
    cf = best[1]
    for _ in range(3):
        res = pts[:, 2] - (cf[0] * pts[:, 0] + cf[1] * pts[:, 1] + cf[2])
        keep = np.abs(res) < 2.0
        cf = np.linalg.lstsq(np.c_[pts[keep, 0], pts[keep, 1], np.ones(keep.sum())], pts[keep, 2], rcond=None)[0]
    res = pts[:, 2] - (cf[0] * pts[:, 0] + cf[1] * pts[:, 1] + cf[2])
    keep = np.abs(res) < 2.0
    info.update(source="measured", plane=[float(cf[0]), float(cf[1]), float(cf[2])], threshold=t,
                n_points=int(keep.sum()), inlier_frac=round(float(keep.mean()), 3),
                rms_vox=round(float(np.sqrt((res[keep] ** 2).mean())), 3),
                z_at_centre=round(float(cf[0] * nx / 2 + cf[1] * ny / 2 + cf[2]), 1))
    for c in cols:
        c["pedestal_z_centre"] = round(float(cf[0] * c["cx"] + cf[1] * c["cy"] + cf[2]), 2)
    if keep.mean() < 0.5:
        info["source"] = "measured_CHECK"
    return info


def _circle3(p):
    (x1, y1), (x2, y2), (x3, y3) = p
    A = np.array([[x2 - x1, y2 - y1], [x3 - x1, y3 - y1]], float) * 2
    b = np.array([x2 ** 2 - x1 ** 2 + y2 ** 2 - y1 ** 2, x3 ** 2 - x1 ** 2 + y3 ** 2 - y1 ** 2], float)
    cx, cy = np.linalg.solve(A, b)
    return cx, cy, np.hypot(x1 - cx, y1 - cy)


def refine_tube(scan, nz, cols, thr, P):
    """元解像度(高さの中ほど 40 枚の平均)で管の外面に円を RANSAC で当てはめ、中心と外径を決める
    (外に触れているフィルム・リングは外れ値)。ゲルが壁から離れて内面が見える所が 200 点以上あれば
    内径はその実測値、なければ 外径 - 管の厚さ(tube_wall_mm)。"""
    vx = P["voxel_um"] / 1000.0
    Hr = 500
    zm = nz // 2
    crops = L.read_crops(scan, cols, Hr, zm - 20, zm + 20)
    rng = np.random.default_rng(0)
    for k, c in enumerate(cols):
        g = ndi.gaussian_filter(crops[k].astype(np.float32), 1.0).mean(axis=0)
        outer = []
        rs = np.arange(300, 490, 0.25)
        for ang in np.linspace(0, 2 * np.pi, 720, endpoint=False):
            xs, ys = Hr + rs * np.cos(ang), Hr + rs * np.sin(ang)
            p = ndi.map_coordinates(g, [ys, xs], order=1)
            dn = np.flatnonzero((p[:-1] >= thr) & (p[1:] < thr))
            if len(dn):
                j = dn[-1]
                r = rs[j] + 0.25 * (p[j] - thr) / (p[j] - p[j + 1])
                outer.append((r * np.cos(ang), r * np.sin(ang)))
        outer = np.array(outer)
        best = None
        for _ in range(600):
            try:
                cx, cy, R = _circle3(outer[rng.choice(len(outer), 3, replace=False)])
            except np.linalg.LinAlgError:
                continue
            if not (11.95 / vx < R < 12.10 / vx):
                continue
            n_in = (np.abs(np.hypot(outer[:, 0] - cx, outer[:, 1] - cy) - R) < 1.0).sum()
            if best is None or n_in > best[0]:
                best = (n_in, cx, cy, R)
        _, cx, cy, R = best
        for _ in range(3):
            keep = np.abs(np.hypot(outer[:, 0] - cx, outer[:, 1] - cy) - R) < 1.0
            q = outer[keep]
            A = np.c_[2 * q[:, 0], 2 * q[:, 1], np.ones(len(q))]
            sx, sy, s = np.linalg.lstsq(A, (q ** 2).sum(1), rcond=None)[0]
            cx, cy, R = sx, sy, np.sqrt(s + sx ** 2 + sy ** 2)
        keep = np.abs(np.hypot(outer[:, 0] - cx, outer[:, 1] - cy) - R) < 1.0
        c["cx"] = int(round(c["cx"] + cx))
        c["cy"] = int(round(c["cy"] + cy))
        c["r_out_px"] = float(R)
        c["tube_fit_inlier_frac"] = round(float(keep.mean()), 3)
        # 内面: 中心を直したあと、壁の内側(9.3-10.6 mm)で「暗い→明るい」の上がり目
        offx, offy = cx - round(cx), cy - round(cy)
        inner = []
        rs2 = np.arange(9.3 / vx, 10.6 / vx, 0.25)
        for ang in np.linspace(0, 2 * np.pi, 720, endpoint=False):
            xs = Hr + cx + rs2 * np.cos(ang); ys = Hr + cy + rs2 * np.sin(ang)
            p = ndi.map_coordinates(g, [ys, xs], order=1)
            up = np.flatnonzero((p[:-1] < thr) & (p[1:] >= thr))
            if len(up):
                j = up[-1]
                inner.append(rs2[j] + 0.25 * (thr - p[j]) / (p[j + 1] - p[j]))
        if len(inner) >= 200:
            c["r_in_px"] = float(np.median(inner))
            c["r_in_source"] = "measured"
        elif keep.mean() < 0.3:
            c["r_in_px"] = 9.95 / vx  # 外面がとれない: 実測6本の内径の中央値
            c["r_in_source"] = "default_CHECK"
        else:
            c["r_in_px"] = float(R - P["tube_wall_mm"] / vx)
            c["r_in_source"] = "outer_minus_wall"
        c["r_in_points"] = int(len(inner))
    del crops


def bottom_points(g, c, z_off, gel, ped, vx):
    """カラムの中で、ゲル(gel)と台座(ped)の中間の値を下向きに横切る z を 16x16 px ブロックごとに求める。
    戻り値: 点 (x, y, z) の配列(全体座標)と、カラム内のブロック数。"""
    H = g.shape[1] // 2
    B = 16
    t = (gel + ped) / 2
    pts, n_area = [], 0
    for by in range(-H, H - B + 1, B):
        for bx in range(-H, H - B + 1, B):
            if np.hypot(bx + B / 2, by + B / 2) > c["r_in_px"] - 1.0 / vx:
                continue
            n_area += 1
            p = g[:, H + by:H + by + B, H + bx:H + bx + B].mean(axis=(1, 2))
            dn = np.flatnonzero((p[:-1] >= t) & (p[1:] < t))
            if not len(dn) or (p[dn[-1] + 1:] >= t).any():
                continue  # 最後の下がり目より下はずっと暗いこと
            j = dn[-1]
            fr = (p[j] - t) / (p[j] - p[j + 1])
            pts.append((c["cx"] + bx + B / 2, c["cy"] + by + B / 2, z_off + j + fr))
    return np.array(pts).reshape(-1, 3), n_area


def fit_plane_ransac(pts, tol=2.0, n_iter=1000):
    rng = np.random.default_rng(0)
    best = None
    for _ in range(n_iter):
        s = pts[rng.choice(len(pts), 3, replace=False)]
        try:
            cf = np.linalg.solve(np.c_[s[:, 0], s[:, 1], np.ones(3)], s[:, 2])
        except np.linalg.LinAlgError:
            continue
        n_in = (np.abs(pts[:, 2] - (cf[0] * pts[:, 0] + cf[1] * pts[:, 1] + cf[2])) < tol).sum()
        if best is None or n_in > best[0]:
            best = (n_in, cf)
    cf = best[1]
    for _ in range(3):
        res = pts[:, 2] - (cf[0] * pts[:, 0] + cf[1] * pts[:, 1] + cf[2])
        keep = np.abs(res) < tol
        cf = np.linalg.lstsq(np.c_[pts[keep, 0], pts[keep, 1], np.ones(keep.sum())], pts[keep, 2], rcond=None)[0]
    res = pts[:, 2] - (cf[0] * pts[:, 0] + cf[1] * pts[:, 1] + cf[2])
    keep = np.abs(res) < tol
    return cf, keep, res


def analyse_mesh(g, c, z_off, contrast):
    H = g.shape[1] // 2
    Rin = c["r_in_px"]
    nb = 2 * H // MESH_BLOCK
    zmap = np.full((nb, nb), np.nan, np.float32)
    prom = np.zeros((nb, nb), np.float32)
    for j in range(nb):
        for i in range(nb):
            yc = (j + 0.5) * MESH_BLOCK - H
            xc = (i + 0.5) * MESH_BLOCK - H
            if np.hypot(xc, yc) > Rin - 0.3 / (L.DEFAULTS["voxel_um"] / 1000):
                continue
            p = g[:, j * MESH_BLOCK:(j + 1) * MESH_BLOCK, i * MESH_BLOCK:(i + 1) * MESH_BLOCK].mean(axis=(1, 2))
            th = p - ndi.grey_opening(p, size=15)
            k = int(np.argmax(th))
            zmap[j, i] = k + z_off
            prom[j, i] = th[k]
    inside = ~np.isnan(zmap)
    good = inside & (prom > 0.05 * contrast)
    frac_good = float(good.sum() / max(inside.sum(), 1))
    if good.sum() < 10:
        return None, dict(mesh_found=False, mesh_reliable_frac=frac_good)
    # 信頼できない所は近くの値で埋め、5x5 のメディアンでならす
    filled = zmap.copy()
    idx = ndi.distance_transform_edt(~good, return_distances=False, return_indices=True)
    filled = filled[idx[0], idx[1]]
    filled = ndi.median_filter(filled, size=5)
    filled[~inside] = np.nan
    return filled, dict(mesh_found=True, mesh_reliable_frac=round(frac_good, 3),
                        mesh_z_median=float(np.nanmedian(filled)),
                        mesh_z_p05=float(np.nanpercentile(filled, 5)),
                        mesh_z_p95=float(np.nanpercentile(filled, 95)))


# ------------------------------------------------------------ 本体
def prepare(scan):
    t0 = time.time()
    P = dict(L.DEFAULTS)
    vx = P["voxel_um"] / 1000.0
    fs = L.slice_files(scan)
    nz = len(fs)
    v4 = tifffile.imread(os.path.join(L.BIN4_DIR, f"{scan}_bin4.tif")).astype(np.float32)
    mid = v4[v4.shape[0] // 2]
    thr0 = float(filters.threshold_otsu(mid[mid > 0]))
    cols = find_columns(v4, thr0)
    wall_px = P["tube_wall_mm"] / vx
    for c in cols:
        c["cx"] = int(round(c["cx_b4"] * 4 + 1.5))
        c["cy"] = int(round(c["cy_b4"] * 4 + 1.5))
        c["r_out_px"] = c["r_out_b4"] * 4
        c["r_in_px"] = c["r_out_px"] - wall_px
    # 時計回りの順に並べる(上→右→下→左、画像の上=y小)
    cxm = np.mean([c["cx"] for c in cols]); cym = np.mean([c["cy"] for c in cols])
    cols.sort(key=lambda c: (np.degrees(np.arctan2(c["cx"] - cxm, -(c["cy"] - cym))) + 360) % 360)
    refine_tube(scan, nz, cols, thr0, P)
    H = int(np.ceil(max(c["r_in_px"] for c in cols))) + 8
    # 粗い蓋の位置(縮小画像)→ 上部を元解像度で読む
    yy4, xx4 = np.mgrid[:v4.shape[1], :v4.shape[2]]
    ztops = []
    for c in cols:
        m = (xx4 - c["cx_b4"]) ** 2 + (yy4 - c["cy_b4"]) ** 2 < (0.7 * c["r_in_px"] / 4) ** 2
        fr = np.array([(s[m] > thr0).mean() for s in v4])
        ztops.append(int(np.flatnonzero(fr > 0.9)[0]) * 4)
    z1 = min(nz, max(ztops) + int(5.0 / vx))
    crops = L.read_crops(scan, cols, H, 0, z1)
    mips = []
    for k, c in enumerate(cols):
        g = ndi.gaussian_filter(crops[k].astype(np.float32), 1.5)
        info, mip, mk = analyse_top(g, c, thr0, P, 0)
        c.update(info)
        mips.append((mip, mk, g[:, H, :].copy()))
    del crops
    # ゲルの参照値(高さの中ほど 20 枚)
    zm = (max(ztops) + nz) // 2
    crops = L.read_crops(scan, cols, H, zm - 10, zm + 10)
    xx, yy, rr = L.radial_grid(H)
    for k, c in enumerate(cols):
        g = ndi.gaussian_filter(crops[k].astype(np.float32), P["smooth_sigma_vox"])
        vals = g[:, rr < c["r_in_px"] - 0.5 / vx]
        c["gel_ref"] = float(np.median(vals[vals > thr0]))
    del crops
    gel = float(np.mean([c["gel_ref"] for c in cols]))
    air = float(np.nanmean([c["air_ref"] for c in cols]))
    thr = (gel + air) / 2
    # 台座の上面(= メッシュの下面)。
    # 台座の上面は再構成の下端付近にある(カラムの外のすき間では最後の 1-2 枚だけ明るい)。
    # 台座の明るさ = 最後のスライスの、カラムの外(外径 + 1.1 mm より外)の中央値。
    # カラムの中で「ゲル → 台座」の中間の値を下向きに横切る位置をブロック(16x16 px)ごとに求め、平面にする。
    os.makedirs(L.WORK_DIR, exist_ok=True)
    pedestal = analyse_pedestal(scan, nz, cols, air, P)
    last = ndi.gaussian_filter(tifffile.imread(fs[-1]).astype(np.float32), 3)
    ny, nx = last.shape
    yy_, xx_ = np.mgrid[:ny, :nx]
    ok = np.hypot(xx_ - nx / 2, yy_ - ny / 2) < min(nx, ny) / 2 - 40
    for c in cols:
        ok &= np.hypot(xx_ - c["cx"], yy_ - c["cy"]) > c["r_out_px"] + 40
    ped_level = float(np.median(last[ok]))
    pedestal["level_last_slice"] = ped_level
    del last, yy_, xx_
    zb0 = max(0, nz - int(4.0 / vx))
    crops = L.read_crops(scan, cols, H, zb0, nz)
    allp, owner, areas = [], [], []
    for k, c in enumerate(cols):
        g = ndi.gaussian_filter(crops[k].astype(np.float32), 1.5)
        pk, na = bottom_points(g, c, zb0, c["gel_ref"], ped_level, vx)
        allp.append(pk); owner += [k] * len(pk); areas.append(na)
        c["bottom_threshold"] = float((c["gel_ref"] + ped_level) / 2)
        c["bottom_candidates"] = int(len(pk))
    del crops
    allp = np.concatenate(allp); owner = np.array(owner)
    # 3本は同じ台座の上 → 3本の点をまとめて 1 枚の平面にする
    if len(allp) >= 30:
        cf, keep, res = fit_plane_ransac(allp)
        frac = keep.sum() / max(sum(areas), 1)
        pedestal.update(plane=[float(cf[0]), float(cf[1]), float(cf[2])], n_points=int(keep.sum()),
                        area_frac=round(float(frac), 3), rms_vox=round(float(np.sqrt((res[keep] ** 2).mean())), 2),
                        source="measured" if frac >= 0.3 else "measured_CHECK")
        for k, c in enumerate(cols):
            c["bottom_plane"] = pedestal["plane"]
            c["bottom_points"] = int((keep & (owner == k)).sum())
            c["bottom_area_frac"] = round(float((keep & (owner == k)).sum() / max(areas[k], 1)), 3)
            c["bottom_z_centre"] = round(float(cf[0] * c["cx"] + cf[1] * c["cy"] + cf[2]), 2)
            c["bottom_source"] = pedestal["source"]
            if c["bottom_z_centre"] > nz:
                c["bottom_source"] += "_below_stack"
    else:
        pedestal["source"] = "stack_end_CHECK"
        for c in cols:
            c["bottom_source"] = "stack_end_CHECK"
    for k, c in enumerate(cols):
        c["index"] = k
        c["name"] = L.sample_name(scan, c["marker"])
    cfg = dict(scan=scan, created=datetime.datetime.now().isoformat(timespec="seconds"),
               script=f"sapvol_prepare.py {VERSION}", n_slices=nz, crop_half_px=H,
               params=P, otsu_bin4=thr0, gel_ref=gel, air_ref=air, threshold=thr,
               threshold_rule="ISO-50 = (gel_ref + air_ref)/2 on gaussian(sigma=smooth_sigma_vox)",
               pedestal=pedestal, columns=cols, elapsed_s=round(time.time() - t0))
    os.makedirs(L.PARAM_DIR, exist_ok=True)
    with open(os.path.join(L.PARAM_DIR, f"{scan}.json"), "w", encoding="utf-8") as f:
        json.dump(cfg, f, indent=1, ensure_ascii=False)
    qc_image(scan, cfg, v4, mips)
    print(f"[done] {scan}: thr {thr:.0f} (gel {gel:.0f}, air {air:.0f}); "
          + "; ".join(f"c{c['index']} {c['marker']} lid z{c['lid_plane'][2]:.0f} t={c['lid_thickness_mm']:.3f}({c['lid_bottom_source']})" for c in cols)
          + f"; ped {ped_level:.0f}; bottom " + ", ".join(f"c{c['index']} {c['bottom_source']} z{c.get('bottom_z_centre', 'NA')} ({c.get('bottom_area_frac', 0)})" for c in cols) + f" nz {nz}"
          + f"  {time.time() - t0:.0f}s", flush=True)


def qc_image(scan, cfg, v4, mips):
    """カラムごとに: 蓋の上の最大値投影(マーカー)と、縮小画像の縦断面に蓋の下面・メッシュの線"""
    vx = cfg["params"]["voxel_um"] / 1000.0
    tiles = []
    lid_tiles = []
    for c, (mip, mk, sec_full) in zip(cfg["columns"], mips):
        # 元解像度の縦断面(中心を通る x 方向)に 蓋の上面・下面
        H = cfg["crop_half_px"]
        a_, b_, cc = c["lid_plane"]
        dxs = np.arange(-H, H)
        ztf = a_ * dxs + cc
        zbf = ztf + c["lid_thickness_mm"] / vx
        za = int(max(0, ztf.min() - 40)); zb_ = int(min(sec_full.shape[0], zbf.max() + 50))
        s = sec_full[za:zb_]
        lo, hi = np.percentile(s, [1, 99.7])
        s8 = np.clip((s - lo) / (hi - lo) * 255, 0, 255).astype(np.uint8)
        im = Image.fromarray(np.stack([s8, s8, s8], -1))
        d = ImageDraw.Draw(im)
        ins = np.abs(dxs) < c["r_in_px"]
        for x in np.flatnonzero(ins):
            d.point((int(x), int(round(ztf[x] - za))), fill=(0, 255, 255))
            d.point((int(x), int(round(zbf[x] - za))), fill=(255, 255, 0))
        t = Image.new("RGB", (im.width, im.height + 14), (20, 20, 20))
        t.paste(im, (0, 14))
        ImageDraw.Draw(t).text((3, 1), f"c{c['index']} full-res 28um, lid fit rms {c['lid_fit_rms_vox']:.2f} vox", fill=(255, 255, 255))
        lid_tiles.append(t)
        lo, hi = np.percentile(mip, [1, 99.7])
        a = np.clip((mip - lo) / (hi - lo) * 255, 0, 255).astype(np.uint8)
        rgb = np.stack([a, a, a], -1)
        rgb[mk] = (rgb[mk] * 0.4 + np.array([255, 80, 0]) * 0.6).astype(np.uint8)
        im1 = Image.fromarray(rgb).resize((300, 300))
        im1.save(os.path.join(L.WORK_DIR, f"{scan}_c{c['index']}_marker.png"))
        cy4 = int(round(c["cy_b4"]))
        x0 = int(round(c["cx_b4"] - c["r_out_px"] / 4 - 6)); x1 = int(round(c["cx_b4"] + c["r_out_px"] / 4 + 6))
        sec = v4[:, cy4, max(0, x0):x1]
        lo, hi = np.percentile(sec, [1, 99.7])
        b = np.clip((sec - lo) / (hi - lo) * 255, 0, 255).astype(np.uint8)
        im2 = Image.fromarray(np.stack([b, b, b], -1))
        d = ImageDraw.Draw(im2)
        a_, b_, cc = c["lid_plane"]
        xs = np.arange(sec.shape[1])
        dx = (xs + max(0, x0)) * 4 + 1.5 - c["cx"]
        zt = (a_ * dx + cc) / 4
        zb = zt + c["lid_thickness_mm"] / vx / 4
        inside = np.abs(dx) < c["r_in_px"]
        for x in xs[inside]:
            d.point((int(x), int(zt[x])), fill=(0, 255, 255))
            d.point((int(x), int(zb[x])), fill=(255, 255, 0))
        if c.get("bottom_plane"):
            pa, pb, pc = c["bottom_plane"]
            for x in xs[inside]:
                xf = (x + max(0, x0)) * 4 + 1.5
                zp = (pa * xf + pb * c["cy"] + pc - cfg["params"]["mesh_thickness_mm"] / vx) / 4
                d.point((int(x), int(zp)), fill=(255, 0, 255))
        im2 = im2.resize((300, int(300 * im2.height / im2.width)))
        t = Image.new("RGB", (300, 300 + im2.height + 30), (20, 20, 20))
        t.paste(im1, (0, 30)); t.paste(im2, (0, 330))
        ImageDraw.Draw(t).text((3, 3), f"c{c['index']} {c['marker']}\n{c['name'][16:]}", fill=(255, 255, 255))
        tiles.append(t)
    W = sum(t.width for t in tiles) + 20
    M = Image.new("RGB", (W, max(t.height for t in tiles) + 18), (20, 20, 20))
    x = 0
    for t in tiles:
        M.paste(t, (x, 18)); x += t.width + 10
    ImageDraw.Draw(M).text((3, 3), f"{scan}  thr {cfg['threshold']:.0f}  cyan=lid top, yellow=lid bottom(count below), magenta=pedestal top - mesh (count above)", fill=(255, 255, 255))
    M.save(os.path.join(L.WORK_DIR, f"{scan}_prepare.png"))
    W = max(t.width for t in lid_tiles)
    M = Image.new("RGB", (W, sum(t.height for t in lid_tiles) + 18), (20, 20, 20))
    y = 18
    for t in lid_tiles:
        M.paste(t, (0, y)); y += t.height
    ImageDraw.Draw(M).text((3, 3), f"{scan}  cyan=lid top (fit), yellow=lid bottom (top + per-column thickness)", fill=(255, 255, 255))
    M.save(os.path.join(L.WORK_DIR, f"{scan}_lid_fullres.png"))


def main():
    scans = sys.argv[1:] or sorted(d for d in os.listdir(L.TIFF_DIR) if os.path.isdir(os.path.join(L.TIFF_DIR, d)))
    for s in scans:
        try:
            prepare(s)
        except Exception as e:
            import traceback
            traceback.print_exc()
            print(f"[error] {s}: {e}", file=sys.stderr, flush=True)


if __name__ == "__main__":
    main()
