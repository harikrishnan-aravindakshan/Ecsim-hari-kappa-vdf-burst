"""Cycle-0 comparison of Case = DoubleHarris and DoubleHarrisDivFree: div(B) maps and the
X-point perturbation along cuts through the lower X-point.
Run:  python3 plot_divB_compare.py
"""
from pathlib import Path
import re

import numpy as np
import matplotlib.pyplot as plt

from check_divB import div_b, RUNS, B0X

HERE = Path(__file__).resolve().parent
DECK = HERE / "DH6_Bg3_divfree.inp"
OUT_DIR = HERE / "figures"


def deck_value(key: str) -> float:
    return float(re.search(rf"^\s*{key}\s*=\s*([-+0-9.eE]+)", DECK.read_text(), re.M).group(1))


def node_b(run: Path) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    d = np.loadtxt(run / "filedsProc00_000000.txt")
    d = d[d[:, 2] == d[:, 2].min()]
    xs, ys = np.unique(d[:, 0]), np.unique(d[:, 1])
    bx = np.zeros((ys.size, xs.size)); by = np.zeros_like(bx)
    iy, ix = np.searchsorted(ys, d[:, 1]), np.searchsorted(xs, d[:, 0])
    bx[iy, ix], by[iy, ix] = d[:, 6], d[:, 7]
    return xs, ys, bx, by


Lx, Ly, delta = deck_value("Lx"), deck_value("Ly"), deck_value("delta")
bg = deck_value("B0z") / B0X
fig, ax = plt.subplots(2, 2, figsize=(10, 9), constrained_layout=True)

for a, (name, run) in zip(ax[0], RUNS.items()):
    d = div_b(run / "filedsProc00_000000.txt")
    vmax = np.abs(d).max()
    im = a.imshow(d, origin="lower", extent=[0, Lx, 0, Ly], cmap="RdBu_r", vmin=-vmax, vmax=vmax, aspect="equal")
    fig.colorbar(im, ax=a, label=r"$\nabla\cdot B\ [B_{0x}/d_i]$")
    a.set_title(f"{name}\nmax|divB| = {vmax:.2e}")
    a.set_xlabel(r"$x\,/\,d_i$"); a.set_ylabel(r"$y\,/\,d_i$")

for name, run in RUNS.items():
    xs, ys, bx, by = node_b(run)
    j0 = np.argmin(np.abs(ys - 0.25 * Ly)); i0 = np.argmin(np.abs(xs - 0.25 * Lx))
    harris = -1.0 + np.tanh((ys - 0.25 * Ly) / delta) - np.tanh((ys - 0.75 * Ly) / delta)
    ax[1, 0].plot(xs, by[j0, :] / B0X, label=name)
    ax[1, 1].plot(ys, bx[:, i0] / B0X - harris, label=name)
ax[1, 0].set_title(r"$\delta B_y$ along $y = L_y/4$")
ax[1, 0].set_xlabel(r"$x\,/\,d_i$"); ax[1, 0].set_ylabel(r"$\delta B_y / B_{0x}$")
ax[1, 1].set_title(r"$\delta B_x$ along $x = L_x/4$")
ax[1, 1].set_xlabel(r"$y\,/\,d_i$"); ax[1, 1].set_ylabel(r"$\delta B_x / B_{0x}$")
ax[1, 1].set_xlim(0.25 * Ly - 10, 0.25 * Ly + 10)
for a in ax[1]:
    a.legend()

fig.suptitle(rf"$L_x \times L_y$ = {Lx:g} $\times$ {Ly:g} $d_i$, $B_g/B_0$ = {bg:.2f} ($\delta$ = {delta:g}), cycle 0")
OUT_DIR.mkdir(exist_ok=True)
fig.savefig(OUT_DIR / "divB_DoubleHarris_vs_DivFree.png", dpi=150)
print("wrote", OUT_DIR / "divB_DoubleHarris_vs_DivFree.png")
