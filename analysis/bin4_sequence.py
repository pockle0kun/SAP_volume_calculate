"""連番TIFF -> 4x4x4 平均縮小した1ファイルの16-bitスタック.

macros/bin_sequence.ijm と同じ処理(Bin... Average)を、1回に4枚ずつ読んで行う。
  - X, Y, Z をそれぞれ4で割り切れる大きさに切り詰める(端の余りは捨てる。左上と先頭を基準)
  - 4x4x4 = 64 ボクセルの平均を四捨五入して uint16 にする
  - ボクセルサイズ = 元のボクセルサイズ x 4 を TIFF に記録する

使い方:
  python bin4_sequence.py <連番フォルダ または その親フォルダ> <出力フォルダ> [--overwrite]
出力: <出力フォルダ>/<フォルダ名>_bin4.tif と <フォルダ名>_bin4_log.txt
"""
import argparse
import datetime
import os
import sys
import time

import numpy as np
import tifffile

SCRIPT_VERSION = "1.0 (2026-11-28)"
B = 4


def bin_folder(src, outroot, overwrite=False):
    name = os.path.basename(os.path.normpath(src))
    files = sorted(os.path.join(src, f) for f in os.listdir(src) if f.lower().endswith((".tif", ".tiff")))
    out = os.path.join(outroot, f"{name}_bin4.tif")
    if os.path.exists(out) and not overwrite:
        print(f"[skip] {name}: {out} あり")
        return
    with tifffile.TiffFile(files[0]) as t:
        first = t.pages[0].asarray()
        xres = t.pages[0].tags["XResolution"].value
        vs_um = xres[1] / xres[0]
    ny, nx = first.shape
    nz = len(files)
    bz, by, bx = nz // B, ny // B, nx // B
    res = np.empty((bz, by, bx), np.uint16)
    t0 = time.time()
    print(f"[start] {name}: {nx}x{ny}x{nz} -> {bx}x{by}x{bz}", flush=True)
    for k in range(bz):
        acc = np.zeros((by, bx), np.float64)
        for f in files[k * B:(k + 1) * B]:
            a = tifffile.imread(f)[:by * B, :bx * B].astype(np.float64)
            acc += a.reshape(by, B, bx, B).sum(axis=(1, 3))
        res[k] = np.rint(acc / (B ** 3)).astype(np.uint16)
        if k % 50 == 0:
            print(f"  {name}: {k}/{bz}  {time.time() - t0:.0f}s", flush=True)
    os.makedirs(outroot, exist_ok=True)
    vs4 = vs_um * B
    tifffile.imwrite(out, res, imagej=True, resolution=(1.0 / vs4, 1.0 / vs4),
                     metadata={"unit": "micron", "spacing": vs4, "axes": "ZYX"})
    with open(out.replace(".tif", "_log.txt"), "w", encoding="utf-8") as lf:
        lf.write(f"date: {datetime.datetime.now().isoformat(timespec='seconds')}\n")
        lf.write(f"script: bin4_sequence.py {SCRIPT_VERSION}\n")
        lf.write(f"input: {os.path.abspath(src)} ({nz} slices, {nx}x{ny}, {first.dtype})\n")
        lf.write(f"output: {os.path.abspath(out)} ({bx}x{by}x{bz}, uint16)\n")
        lf.write(f"method: 4x4x4 average, rounded; cropped to {bx * B}x{by * B}x{bz * B} from origin\n")
        lf.write(f"voxel: {vs_um:.3f} um -> {vs4:.3f} um\n")
        lf.write(f"value min/max: {res.min()} {res.max()}\n")
        lf.write(f"elapsed: {time.time() - t0:.0f} s\n")
    print(f"[done] {name}: {bx}x{by}x{bz}, {time.time() - t0:.0f}s", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("input")
    ap.add_argument("outdir")
    ap.add_argument("--overwrite", action="store_true")
    a = ap.parse_args()
    subs = sorted(os.path.join(a.input, d) for d in os.listdir(a.input) if os.path.isdir(os.path.join(a.input, d)))
    for s in (subs or [a.input]):
        try:
            bin_folder(s, a.outdir, a.overwrite)
        except Exception as e:
            print(f"[error] {s}: {e}", file=sys.stderr, flush=True)


if __name__ == "__main__":
    main()
