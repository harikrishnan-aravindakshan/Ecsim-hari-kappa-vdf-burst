"""Cycle-0 check of the species currents loaded by Case = DoubleHarrisDivFree.

For each run: loader drift J_z,s / rho_s of the sheet species at the two sheet centres, its maximum
anywhere, the share of the sheet current carried by the ions, and the total particle current at the
lower sheet centre relative to the Harris current c B0x / (4 pi delta).

Run:  python3 check_harris_currents.py
"""
from pathlib import Path
import re

import h5py
import numpy as np

# ---- paths and settings -------------------------------------------------
HERE = Path(__file__).resolve().parent
RUNS = {"deck w0, CurrentFromAmpere": HERE.parent / "bg3_init_compare" / "run_DoubleHarrisDivFree_v2",
        "w0 = 1/6 5/6, CurrentFromAmpere": HERE / "w0fix_divfree",
        "deck w0, Harris currents": HERE / "harris_currents"}
DECK = HERE / "harris_currents.inp"
# -------------------------------------------------------------------------

text = DECK.read_text()
val = lambda k: float(re.search(rf"^\s*{k}\s*=\s*([-+0-9.eE]+)", text, re.M).group(1))
Ly, delta, B0x = val("Ly"), val("delta"), val("B0x")
j_harris = B0x / (4 * np.pi * delta)                         # c = 1

for name, run in RUNS.items():
    f = run / "DoubleHarris-Fields_000000.h5"
    if not f.exists():
        print(f"{name}: no cycle-0 file yet")
        continue
    b = h5py.File(f, "r")["Step#0/Block"]
    g = lambda k: np.array(b[k]["0"])[0]
    ny = g("rho_0").shape[0] - 1
    jB, jT = int(round(0.25 * ny)), int(round(0.75 * ny))
    print(name)
    for s in (0, 1):
        jz, rho = g(f"Jz_{s}"), g(f"rho_{s}")
        u = np.abs(np.sqrt(g(f"Jx_{s}") ** 2 + g(f"Jy_{s}") ** 2 + jz ** 2)) / np.maximum(np.abs(rho), 1e-10)
        print(f"  species {s}: drift at lower / upper sheet centre {np.median(jz[jB] / rho[jB]):+.5f} / "
              f"{np.median(jz[jT] / rho[jT]):+.5f} c,  max |drift| anywhere {u.max():.3g} c")
    jtot = sum(g(f"Jz_{s}") for s in range(4))
    ji = g("Jz_1") + g("Jz_3")
    print(f"  ion share of the sheet current at the lower centre: {np.median(ji[jB] / jtot[jB]):.3f}  (Harris: 5/6 = 0.833)")
    print(f"  total particle J_z at the lower centre / (c B0x / 4 pi delta): {np.median(jtot[jB]) / -j_harris:.3f}  (Harris: 1)")
