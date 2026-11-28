"""Shared helpers for the SAP volume analysis (4x4x4 binned stacks).

All paths are relative to D:\\SAP_VolumeCalculate (ASCII only).
"""
from pathlib import Path
import json
import numpy as np
import tifffile
from scipy import ndimage as ndi

ROOT = Path(r"D:\SAP_VolumeCalculate")
BIN = ROOT / "work" / "bin4"
OUT = ROOT / "results"
OUT.mkdir(exist_ok=True)

VOXEL_UM = 7.1          # original voxel size (um)
BINF = 4                # 4x4x4 average binning
VX_MM = VOXEL_UM * BINF / 1000.0     # binned voxel edge (mm) = 0.0284
VOX_MM3 = VX_MM ** 3                 # binned voxel volume (mm^3)

SCANS = {
    "wet_EFP": "wet_EFP_full_bin4.tif",
    "wet_ZEB": "wet_ZEB_full_bin4.tif",
    "dry_EFP": "dry_EFP_bin4.tif",
    "dry_ZEB": "dry_ZEB_bin4.tif",
}


def load(name):
    return tifffile.imread(BIN / SCANS[name]).astype(np.float32)


def fit_circle(xs, ys):
    """Algebraic (Kasa) least-squares circle fit. Returns cx, cy, r."""
    A = np.c_[2 * xs, 2 * ys, np.ones_like(xs)]
    b = xs ** 2 + ys ** 2
    (cx, cy, c), *_ = np.linalg.lstsq(A, b, rcond=None)
    return cx, cy, np.sqrt(c + cx ** 2 + cy ** 2)


def column_circle(vol, z0, z1):
    """Fit the inner wall of the column.

    The column interior (sand + pore fluid) is brighter on average than the
    space outside the acrylic tube. Average over z0..z1, threshold with Otsu,
    keep the largest component, and fit a circle to its boundary points that
    do not touch the image border (wet scans are cut at the top/bottom edge).
    """
    from skimage.filters import threshold_otsu
    from skimage.measure import label
    m = ndi.gaussian_filter(vol[z0:z1].mean(0), 2)
    t = threshold_otsu(m)
    bw = m > t
    lab = label(bw)
    if lab.max() == 0:
        raise RuntimeError("no column found")
    big = lab == (np.argmax(np.bincount(lab.ravel())[1:]) + 1)
    big = ndi.binary_fill_holes(big)
    edge = big & ~ndi.binary_erosion(big)
    ys, xs = np.nonzero(edge)
    H, W = big.shape
    keep = (ys > 2) & (ys < H - 3) & (xs > 2) & (xs < W - 3)
    cx, cy, r = fit_circle(xs[keep].astype(float), ys[keep].astype(float))
    return dict(cx=float(cx), cy=float(cy), r=float(r), otsu=float(t))


def disk_mask(shape, cx, cy, r):
    H, W = shape
    yy, xx = np.mgrid[:H, :W]
    return (xx - cx) ** 2 + (yy - cy) ** 2 <= r * r


def radius_map(shape, cx, cy):
    H, W = shape
    yy, xx = np.mgrid[:H, :W]
    return np.hypot(xx - cx, yy - cy)


def save_json(obj, name):
    p = OUT / name
    with open(p, "w", encoding="utf-8") as f:
        json.dump(obj, f, indent=1, ensure_ascii=False, default=float)
    return p
