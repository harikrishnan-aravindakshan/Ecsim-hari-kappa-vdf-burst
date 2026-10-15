"""Cycle-0 check of the double-Harris particle loaders (MaxwellianDoubleGEM, KappaDoubleGEM).

For each run, at cycle 0:
  - drift J_z,s / rho_s of each species at the lower sheet centre and at y = centre -+ delta
    (Harris: the same value w0_s at all three points; the old loader gave 0, 1.76 and 0.24 w0
    with the wrong sign for one species),
  - drift at the upper sheet centre (Harris: -w0_s),
  - total particle J_z at the lower sheet centre / (curl B)_z / 4 pi from the loaded B_x.

Run:  python3 check_loader.py
"""
from pathlib import Path
import re

import h5py
import numpy as np

# ---- paths and settings -------------------------------------------------
HERE = Path(__file__).resolve().parent
RUNS = ["maxwell_wp", "kappa5_wp", "kappa5_pertb"]
# -------------------------------------------------------------------------


def deck_list(deck: Path, key: str) -> list[float]:
    line = re.search(rf"^\s*{key}\s*=([^#\n]*)", deck.read_text(), re.M).group(1)
    return [float(v) for v in line.split()]


for name in RUNS:
    deck = HERE / f"{name}.inp"
    Ly, delta = deck_list(deck, "Ly")[0], deck_list(deck, "delta")[0]
    w0 = deck_list(deck, "w0")
    with h5py.File(HERE / name / "DoubleHarris-Fields_000000.h5", "r") as h:
        b = h["Step#0/Block"]
        g = lambda k: np.array(b[k]["0"])[1]                   # z layer 1, shape (ny+1, nx+1)
        ny = g("rho_0").shape[0] - 1
        dy = Ly / ny
        y = np.arange(ny + 1) * dy
        jB, jT = int(round(0.25 * ny)), int(round(0.75 * ny))
        off = int(round(delta / dy))
        print(f"{name}  (w0 = {w0}, delta = {delta:g}, {off} cells per delta)")
        for s in range(len(w0)):
            u = g(f"Jz_{s}") / np.where(np.abs(g(f"rho_{s}")) > 0, g(f"rho_{s}"), np.nan)
            m = lambda j: np.nanmedian(u[j])
            print(f"  species {s}: drift / w0 at lower centre - delta, centre, + delta: "
                  f"{m(jB - off) / w0[s]:+.3f} {m(jB) / w0[s]:+.3f} {m(jB + off) / w0[s]:+.3f};"
                  f"  upper centre: {m(jT) / w0[s]:+.3f}")
        jz = sum(g(f"Jz_{s}") for s in range(len(w0)))
        bx = g("Bx")
        curl_z = -np.gradient(bx, dy, axis=0) / (4 * np.pi)   # (curl B)_z / 4 pi, c = 1
        ji = sum(g(f"Jz_{s}") for s in range(len(w0)) if w0[s] < 0)
        print(f"  total particle J_z / (curl B)_z/4pi at the lower centre: {np.median(jz[jB] / curl_z[jB]):.3f}"
              f",  ion share {np.median(ji[jB] / jz[jB]):.3f}")
