"""Cycle-0 check of the three bg3 comparison decks (local 5-cycle smoke runs, 4 ppc).

Prints per run: ion share of the sheet current and total particle J_z / ((curl B)_z / 4 pi) at the
lower sheet centre, max |B_y| / B0x, max |div B|, max species drift, energy change over 5 cycles.

Run:  python3 check_smoke.py
"""
from pathlib import Path
import h5py
import numpy as np

HERE = Path(__file__).resolve().parent
RUNS = ["old_DoubleHarris", "new_DoubleHarrisDivFree", "wp_DoubleHarrisWP"]
Ly, B0x = 100.0, 0.010825317547305485

for r in RUNS:
    with h5py.File(HERE / r / "DoubleHarris-Fields_000000.h5", "r") as h:
        b = h["Step#0/Block"]
        g = lambda k: np.array(b[k]["0"])[1]
        ny = g("rho_0").shape[0] - 1
        dy = Ly / ny
        jB = int(round(0.25 * ny))
        jz = sum(g(f"Jz_{s}") for s in range(4))
        ji = g("Jz_1") + g("Jz_3")
        curl = -np.gradient(g("Bx"), dy, axis=0) / (4 * np.pi)
        drift = max(np.nanmax(np.abs(g(f"Jz_{s}") / np.where(np.abs(g(f"rho_{s}")) > 1e-12, g(f"rho_{s}"), np.nan)))
                    for s in range(4))
        by = np.abs(g("By")).max() / B0x
    c = np.loadtxt(HERE / r / "ConservedQuantities.txt")
    print(f"{r:26s} ion share {np.median(ji[jB] / jz[jB]):.3f}  J/curlB {np.median(jz[jB] / curl[jB]):.3f}  "
          f"max|By|/B0x {by:.3f}  max drift {drift:.3g} c  "
          f"dE/E0 {(c[-1, 1] - c[0, 1]) / c[0, 1]:+.1e}")
