"""Rigaku VOX (Vox1999a) -> 連番TIFF 変換.

VOXの構造:
  先頭にテキストヘッダ(最後が "##\\f\\n")、その直後に生のボクセルデータ。
  VolumeSize X Y Z / Field 0 (... Size 16 ... Format ui ...) / Endian L
  -> リトルエンディアン uint16 (Size 32, Format f なら float32)、X が最速で並ぶ。
  ヘッダ長 = ファイルサイズ - X*Y*Z*バイト数 で求め、"##\\f\\n" で終わることを確認する。

値は変換しない(VOXに入っている生の値をそのまま書く)。
ヘッダの Scale / Offset (表示用の換算) はログに残す。
ボクセルサイズは VolumeScale (mm と仮定) を µm にして TIFF に記録する。

使い方:
  python vox_to_tiff.py <入力.VOX または フォルダ> <出力フォルダ> [--max-slices N] [--overwrite]
出力: <出力フォルダ>/<VOX名>/<VOX名>_0000.tif ... と <VOX名>_voxlog.txt
"""
import argparse
import datetime
import os
import re
import sys
import time

import numpy as np
import tifffile

SCRIPT_VERSION = "1.0 (2026-11-28)"
DTYPES = {("ui", 16): "<u2", ("f", 32): "<f4", ("uc", 8): "u1", ("us", 16): "<u2", ("si", 16): "<i2"}


def read_header(path):
    with open(path, "rb") as fh:
        head = fh.read(8192)
    if not head.startswith(b"Vox1999a"):
        raise ValueError(f"{path}: Vox1999a ファイルではない")
    text = head.decode("latin-1")
    m = re.search(r"VolumeSize (\d+) (\d+) (\d+)", text)
    nx, ny, nz = map(int, m.groups())
    f = re.search(r'Field 0 \(Position \d+ Size (\d+) Name "\w+" Format (\w+) Scale ([-\d.eE]+) Offset ([-\d.eE]+)\)', text)
    bits, fmt, scale, offset = int(f.group(1)), f.group(2), float(f.group(3)), float(f.group(4))
    endian = re.search(r"Endian (\w)", text).group(1)
    if endian != "L":
        raise ValueError(f"{path}: Endian {endian} は未対応")
    vs = re.search(r"VolumeScale ([\d.eE]+) ([\d.eE]+) ([\d.eE]+)", text)
    vscale = tuple(float(v) for v in vs.groups())
    dtype = np.dtype(DTYPES[(fmt, bits)])
    nbytes = nx * ny * nz * dtype.itemsize
    hlen = os.path.getsize(path) - nbytes
    if hlen <= 0 or head[hlen - 4:hlen] != b"##\x0c\n":
        raise ValueError(f"{path}: ヘッダ長 {hlen} が不正(サイズが合わない)")
    return dict(nx=nx, ny=ny, nz=nz, dtype=dtype, hlen=hlen, scale=scale, offset=offset,
                vscale_mm=vscale, header_text=head[:hlen].decode("latin-1").rstrip("\x0c\n#"))


def convert(path, outroot, max_slices=None, overwrite=False):
    name = os.path.splitext(os.path.basename(path))[0]
    h = read_header(path)
    outdir = os.path.join(outroot, name)
    logpath = os.path.join(outroot, f"{name}_voxlog.txt")
    if os.path.exists(logpath) and not overwrite and max_slices is None:
        print(f"[skip] {name}: 変換済み({logpath} あり)")
        return
    os.makedirs(outdir, exist_ok=True)
    vol = np.memmap(path, dtype=h["dtype"], mode="r", offset=h["hlen"], shape=(h["nz"], h["ny"], h["nx"]))
    nz = h["nz"] if max_slices is None else min(max_slices, h["nz"])
    vs_um = h["vscale_mm"][0] * 1000.0
    digits = max(4, len(str(h["nz"] - 1)))
    t0 = time.time()
    gmin, gmax = np.inf, -np.inf
    print(f"[start] {name}: {h['nx']}x{h['ny']}x{h['nz']} {h['dtype']} -> {outdir}", flush=True)
    for z in range(nz):
        sl = np.asarray(vol[z])
        gmin, gmax = min(gmin, sl.min()), max(gmax, sl.max())
        tifffile.imwrite(os.path.join(outdir, f"{name}_{z:0{digits}d}.tif"), sl, imagej=True,
                         resolution=(1.0 / vs_um, 1.0 / vs_um),
                         metadata={"unit": "micron", "spacing": h["vscale_mm"][2] * 1000.0})
        if z % 100 == 0:
            print(f"  {name}: {z}/{nz}  {time.time() - t0:.0f}s", flush=True)
    del vol
    with open(logpath if max_slices is None else logpath.replace(".txt", "_TEST.txt"), "w", encoding="utf-8") as lf:
        lf.write(f"date: {datetime.datetime.now().isoformat(timespec='seconds')}\n")
        lf.write(f"script: vox_to_tiff.py {SCRIPT_VERSION}\n")
        lf.write(f"input: {os.path.abspath(path)} ({os.path.getsize(path)} bytes)\n")
        lf.write(f"output: {os.path.abspath(outdir)} ({nz} slices)\n")
        lf.write(f"size XYZ: {h['nx']} {h['ny']} {h['nz']}\n")
        lf.write(f"dtype: {h['dtype']}  header bytes: {h['hlen']}\n")
        lf.write(f"voxel (VolumeScale, mm assumed): {h['vscale_mm']} -> {vs_um:.3f} um written to TIFF\n")
        lf.write(f"VOX Scale/Offset (not applied): {h['scale']} {h['offset']}\n")
        lf.write(f"raw value min/max: {gmin} {gmax}\n")
        lf.write(f"elapsed: {time.time() - t0:.0f} s\n")
        lf.write("---- VOX header ----\n" + h["header_text"] + "\n")
    print(f"[done] {name}: {nz} slices, min/max {gmin}/{gmax}, {time.time() - t0:.0f}s", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("input")
    ap.add_argument("outdir")
    ap.add_argument("--max-slices", type=int, default=None, help="テスト用:先頭N枚だけ書く")
    ap.add_argument("--overwrite", action="store_true")
    a = ap.parse_args()
    if os.path.isdir(a.input):
        # *_PREVIEW.VOX は再構成前のプレビュー(1枚のみ)なので対象外
        files = sorted(os.path.join(a.input, f) for f in os.listdir(a.input)
                       if f.upper().endswith(".VOX") and not f.upper().endswith("_PREVIEW.VOX"))
    else:
        files = [a.input]
    for f in sorted(files, key=os.path.getsize):
        try:
            convert(f, a.outdir, a.max_slices, a.overwrite)
        except Exception as e:  # 1つ失敗しても他は続ける
            print(f"[error] {f}: {e}", file=sys.stderr, flush=True)


if __name__ == "__main__":
    main()
