"""Case = DoubleHarris vs DoubleHarrisDivFree, 500-cycle 2D bg3 runs.

Figures (in figures/):
  1. divB_maps_and_time.png : div B maps at the first and last output, max|div B| vs time
  2. energy_vs_time.png     : change of electron / ion kinetic, field and total energy (one row per run)
  3. jz_maps_last.png       : total J_z at the last output

Run:  python3 plot_init_compare.py
"""
from pathlib import Path
import re

import h5py
import numpy as np
import matplotlib.pyplot as plt

# ---- paths and settings -------------------------------------------------
HERE = Path(__file__).resolve().parent
RUNS = {"DoubleHarris": HERE / "run_DoubleHarris",
        "DoubleHarrisDivFree": HERE / "run_DoubleHarrisDivFree_v2"}
DECK = HERE / "run_DoubleHarrisDivFree_v2.inp"
OUT_DIR = HERE / "figures_v2"
# -------------------------------------------------------------------------


def deck_value(key: str) -> float:
    return float(re.search(rf"^\s*{key}\s*=\s*([-+0-9.eE]+)", DECK.read_text(), re.M).group(1))


def deck_list(key: str) -> list[float]:
    line = re.search(rf"^\s*{key}\s*=([^#\n]*)", DECK.read_text(), re.M).group(1)
    return [float(v) for v in line.split()]


Lx, Ly, delta, dt = deck_value("Lx"), deck_value("Ly"), deck_value("delta"), deck_value("dt")
B0x, B0z = deck_value("B0x"), deck_value("B0z")
qom = deck_list("qom")
omega_ci = abs(qom[1]) * B0x                     # c = 1: Omega_ci / omega_pi = (q/m)_i B0x
title = rf"$L_x \times L_y$ = {Lx:g} $\times$ {Ly:g} $d_i$, $B_g/B_0$ = {B0z / B0x:.2f} ($\delta$ = {delta:g})"


def field(f: Path, name: str) -> np.ndarray:
    with h5py.File(f, "r") as h:
        return np.array(h["Step#0/Block"][name]["0"])[0]      # z = 0 plane, (ny+1, nx+1)


def fields_files(run: Path) -> list[tuple[int, Path]]:
    out = [(int(p.stem.split("_")[-1]), p) for p in run.glob("DoubleHarris-Fields_*.h5")]
    return sorted(out)


OUT_DIR.mkdir(exist_ok=True)
extent = [0, Lx, 0, Ly]

# 1. div B ---------------------------------------------------------------
fig, ax = plt.subplots(1, 5, figsize=(17, 5.5), constrained_layout=True,
                       gridspec_kw={"width_ratios": [1, 1, 1, 1, 1.6]})
k = 0
for name, run in RUNS.items():
    files = fields_files(run)
    for cyc, f in (files[0], files[-1]):
        d = field(f, "divB") / B0x
        vmax = max(np.abs(d).max(), 1e-30)
        im = ax[k].imshow(d, origin="lower", extent=extent, cmap="RdBu_r", vmin=-vmax, vmax=vmax)
        fig.colorbar(im, ax=ax[k], shrink=0.8, label=r"$\nabla\cdot B\ [B_{0x}/d_i]$")
        ax[k].set_title(f"{name}\ncycle {cyc}, max = {vmax:.1e}", fontsize=9)
        ax[k].set_xlabel(r"$x\,/\,d_i$")
        k += 1
    t = np.array([c for c, _ in files]) * dt * omega_ci
    mx = np.array([np.abs(field(f, "divB")).max() / B0x for _, f in files])
    ax[4].semilogy(t, np.maximum(mx, 1e-30), "o-", label=name)
ax[0].set_ylabel(r"$y\,/\,d_i$")
ax[4].set_xlabel(r"$t\,\Omega_{ci}$")
ax[4].set_ylabel(r"max$|\nabla\cdot B|\ [B_{0x}/d_i]$")
ax[4].legend()
fig.suptitle(title)
fig.savefig(OUT_DIR / "divB_maps_and_time.png", dpi=150)

# 2. energies: one row per run, so no curve hides another --------------
fig, ax = plt.subplots(2, 3, figsize=(15, 8), constrained_layout=True, sharex=True)
for row, (name, run) in enumerate(RUNS.items()):
    c = np.loadtxt(run / "ConservedQuantities.txt")
    t = c[:, 0] * dt * omega_ci
    ns = len(qom)
    K = np.array([c[:, 13 + 3 * s] for s in range(ns)])        # column 14 + 3 s (1-based)
    Ke = sum(K[s] for s in range(ns) if qom[s] < 0)
    Ki = sum(K[s] for s in range(ns) if qom[s] > 0)
    E0 = c[0, 1]
    ax[row, 0].plot(t, (Ke - Ke[0]) / E0, "C3", label="electrons")
    ax[row, 0].plot(t, (Ki - Ki[0]) / E0, "C0", label="ions")
    ax[row, 1].plot(t, (c[:, 8] - c[0, 8]) / E0, "C2", label="magnetic")
    ax[row, 1].plot(t, (c[:, 3] - c[0, 3]) / E0, "C1", label="electric")
    ax[row, 2].plot(t, (c[:, 1] - E0) / E0, "k", label="total")
    ax[row, 0].set_ylabel(f"{name}\n" + r"change / $E_{tot}(0)$")
    for a in ax[row]:
        a.axhline(0, color="gray", lw=0.5)
        a.legend(fontsize=8)
ax[0, 0].set_title("kinetic energy change")
ax[0, 1].set_title("field energy change")
ax[0, 2].set_title("total energy change")
for a in ax[1]:
    a.set_xlabel(r"$t\,\Omega_{ci}$")
fig.suptitle(title)
fig.savefig(OUT_DIR / "energy_vs_time.png", dpi=150)

# 3. J_z at the last output ----------------------------------------------
fig, ax = plt.subplots(1, 2, figsize=(9, 8), constrained_layout=True)
jz = {}
for name, run in RUNS.items():
    cyc, f = fields_files(run)[-1]
    jz[name] = (cyc, sum(field(f, f"Jz_{s}") for s in range(len(qom))))
vmax = max(np.abs(j).max() for _, j in jz.values())
for a, (name, (cyc, j)) in zip(ax, jz.items()):
    im = a.imshow(j, origin="lower", extent=extent, cmap="RdBu_r", vmin=-vmax, vmax=vmax)
    a.set_title(rf"{name}, $t\,\Omega_{{ci}}$ = {cyc * dt * omega_ci:.2f}")
    a.set_xlabel(r"$x\,/\,d_i$")
    a.set_ylabel(r"$y\,/\,d_i$")
fig.colorbar(im, ax=ax, shrink=0.8, label=r"$J_z$ (code units)")
fig.suptitle(title)
fig.savefig(OUT_DIR / "jz_maps_last.png", dpi=150)

print("wrote figures to", OUT_DIR)
for name, run in RUNS.items():
    files = fields_files(run)
    print(f"{name}: {len(files)} Fields files, cycles {files[0][0]}..{files[-1][0]}")
