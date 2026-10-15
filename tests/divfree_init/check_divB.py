"""div(B) at cycle 0 (and later) for Case = DoubleHarris vs DoubleHarrisDivFree.

Reads the ascii field files (filedsProc00_<cycle>.txt: x y z Ex Ey Ez Bx By Bz ...) of the two
test runs, takes the node B of the z = 0 plane and applies the code's divN2C stencil
(differences averaged over the transverse node pair), periodic in x and y.
Run:  python3 check_divB.py
"""
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
RUNS = {"DoubleHarris": HERE / "out_old", "DoubleHarrisDivFree": HERE / "out_divfree"}
B0X = 0.010825317547305485
CYCLES = [0, 1, 5]


def div_b(path: Path) -> np.ndarray:
    d = np.loadtxt(path)
    d = d[d[:, 2] == d[:, 2].min()]                      # z = 0 plane
    xs, ys = np.unique(d[:, 0]), np.unique(d[:, 1])
    bx = np.zeros((ys.size, xs.size)); by = np.zeros_like(bx)
    iy, ix = np.searchsorted(ys, d[:, 1]), np.searchsorted(xs, d[:, 0])
    bx[iy, ix], by[iy, ix] = d[:, 6], d[:, 7]
    bx, by = bx[:-1, :-1], by[:-1, :-1]                  # last node row/column = periodic copy
    dx, dy = xs[1] - xs[0], ys[1] - ys[0]
    sx = lambda a: np.roll(a, -1, axis=1)
    sy = lambda a: np.roll(a, -1, axis=0)
    dbx = 0.5 * ((sx(bx) - bx) + (sx(sy(bx)) - sy(bx))) / dx
    dby = 0.5 * ((sy(by) - by) + (sx(sy(by)) - sx(by))) / dy
    return (dbx + dby) / B0X


for name, run in RUNS.items():
    for c in CYCLES:
        f = run / f"filedsProc00_{c:06d}.txt"
        if f.exists():
            d = div_b(f)
            print(f"{name:20s} cycle {c}: max|divB| = {np.abs(d).max():.3e}, rms = {np.sqrt(np.mean(d**2)):.3e}  [B0x/d_i]")
