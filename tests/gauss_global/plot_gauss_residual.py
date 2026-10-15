"""Gauss's law residual div E - 4 pi rho, correction off vs on.

Reads GaussResidual.txt and GaussResidualMap_000_<cycle>.txt written by ECsim
(GaussDiagnostic > 0) in the two run folders and writes one figure.

Run:  python3 plot_gauss_residual.py
"""
from pathlib import Path
import re

import numpy as np
import matplotlib.pyplot as plt

# ---- paths and settings -------------------------------------------------
HERE = Path(__file__).resolve().parent
RUN_OFF = HERE / "out_off"
RUN_ON = HERE / "out_on"
DECK = HERE / "DH_gauss_on.inp"
MAP_CYCLE = 250
OUT_DIR = HERE / "figures"
# -------------------------------------------------------------------------


def deck_value(text: str, key: str) -> float:
    m = re.search(rf"^\s*{key}\s*=\s*([-+0-9.eE]+)", text, re.M)
    return float(m.group(1))


def read_map(run: Path, cycle: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    d = np.loadtxt(run / f"GaussResidualMap_000_{cycle:06d}.txt")
    x, y, r = d[:, 0], d[:, 1], d[:, 3]
    xs, ys = np.unique(x), np.unique(y)
    R = np.zeros((ys.size, xs.size))
    R[np.searchsorted(ys, y), np.searchsorted(xs, x)] = r
    return xs, ys, R


deck = DECK.read_text()
dt = deck_value(deck, "dt")
Lx, Ly = deck_value(deck, "Lx"), deck_value(deck, "Ly")
nx, ny = int(deck_value(deck, "nxc")), int(deck_value(deck, "nyc"))
bg = deck_value(deck, "B0z") / deck_value(deck, "B0x")
delta = deck_value(deck, "delta")

off = np.loadtxt(RUN_OFF / "GaussResidual.txt")
on = np.loadtxt(RUN_ON / "GaussResidual.txt")

xs, ys, R_off = read_map(RUN_OFF, MAP_CYCLE)
_, _, R_on = read_map(RUN_ON, MAP_CYCLE)

fig, ax = plt.subplots(2, 2, figsize=(11, 8.5), constrained_layout=True)

for data, label, c in [(off, "correction off", "C3"), (on, "correction on (global)", "C0")]:
    t = data[:, 0] * dt
    ax[0, 0].semilogy(t, data[:, 1], color=c, label=label)
    ax[0, 1].semilogy(t, data[:, 2], color=c, label=label)
ax[0, 0].set_title(r"rms$(\nabla\cdot\mathbf{E} - 4\pi\rho)$")
ax[0, 1].set_title(r"max$|\nabla\cdot\mathbf{E} - 4\pi\rho|$")
for a in ax[0]:
    a.set_xlabel(r"$t\,\omega_{pi}$")
    a.legend()

vmax = np.abs(R_off).max()
for a, R, label in [(ax[1, 0], R_off, "off"), (ax[1, 1], R_on, "on")]:
    im = a.pcolormesh(xs, ys, R, cmap="RdBu_r", vmin=-vmax, vmax=vmax, shading="nearest")
    a.set_aspect("equal")
    a.set_xlabel(r"$x\,/\,d_i$")
    a.set_ylabel(r"$y\,/\,d_i$")
    a.set_title(rf"correction {label}, $t\,\omega_{{pi}}$ = {MAP_CYCLE * dt:g}")
fig.colorbar(im, ax=ax[1, :], label=r"$\nabla\cdot\mathbf{E} - 4\pi\rho$", shrink=0.9)

fig.suptitle(rf"$L_x \times L_y$ = {Lx:g} $\times$ {Ly:g} $d_i$ ({nx} $\times$ {ny} cells), "
             rf"$B_g/B_0$ = {bg:.2f} ($\delta$ = {delta:g})")

OUT_DIR.mkdir(exist_ok=True)
out = OUT_DIR / "gauss_residual_off_vs_on.png"
fig.savefig(out, dpi=150)
print(f"wrote {out}")
print(f"final rms: off {off[-1, 1]:.3e}, on {on[-1, 1]:.3e}, ratio {off[-1, 1] / on[-1, 1]:.1f}")
