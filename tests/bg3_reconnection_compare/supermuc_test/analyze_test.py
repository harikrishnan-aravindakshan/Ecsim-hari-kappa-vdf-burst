"""Analysis of the SuperMUC test runs of the three bg3 init decks (old_DoubleHarris,
new_DoubleHarrisDivFree, wp_DoubleHarrisWP; 1000 cycles, 400 ranks).

Printed:
  1. cycle 0: ion share of the sheet current and total particle J_z / ((curl B)_z / 4 pi) at the
     lower sheet centre, max |B_y| / B0x, largest species drift |J_s| / rho_s
  2. energy change over the run: total, and electron / ion kinetic, both / E_tot(0)
  3. wall time per cycle from the Fields-file times (median over the 100-cycle intervals,
     so the particle dumps are excluded), the extra time of each dump, and the
     estimate for the production run (370000 cycles, 400 ranks)
Figures (in OUT_DIR):
  energy_vs_time.png  change of electron / ion kinetic, magnetic / electric and total energy
  divB_vs_time.png    max |div B| / B0x vs time (cycle 0 is skipped: the code writes div B = 0 there)
  jz_last.png         total J_z at the last Fields output of each run

Run:  python3 analyze_test.py
"""
from pathlib import Path
import re

import h5py
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# ---- paths and settings -------------------------------------------------
RUN_ROOT = Path("/hppfs/scratch/04/di93fip/bg3-init-compare-test")   # SaveDirName without the run name
DECK_DIR = Path(__file__).resolve().parent                          # the three test .inp files
OUT_DIR = Path(__file__).resolve().parent / "figures"
RUNS = ["old_DoubleHarris", "new_DoubleHarrisDivFree", "wp_DoubleHarrisWP"]
PRODUCTION_CYCLES = 370000
WALL_LIMIT_H = 48.0                                                 # SuperMUC-NG general partition
# -------------------------------------------------------------------------


def deck_list(deck: Path, key: str) -> list[float]:
    line = re.search(rf"^\s*{key}\s*=([^#\n]*)", deck.read_text(), re.M).group(1)
    return [float(v) for v in line.split()]


def deck_value(deck: Path, key: str) -> float:
    return deck_list(deck, key)[0]


def fields_files(run: Path) -> list[tuple[int, Path]]:
    return sorted((int(p.stem.split("_")[-1]), p) for p in run.glob("DoubleHarris-Fields_*.h5"))


def read(f: Path, name: str) -> np.ndarray:
    with h5py.File(f, "r") as h:
        return np.array(h["Step#0/Block"][name]["0"])[1]            # z layer 1, shape (ny+1, nx+1)


deck = DECK_DIR / f"{RUNS[0]}.inp"
Lx, Ly, delta, dt = (deck_value(deck, k) for k in ("Lx", "Ly", "delta", "dt"))
B0x, B0z = deck_value(deck, "B0x"), deck_value(deck, "B0z")
qom = deck_list(deck, "qom")
ns = len(qom)
dump_every = int(deck_value(deck, "ParticlesOutputCycle"))
nranks = int(deck_value(deck, "XLEN") * deck_value(deck, "YLEN") * deck_value(deck, "ZLEN"))
omega_ci = abs(qom[1]) * B0x                                         # c = 1
title = rf"$L_x \times L_y$ = {Lx:g} $\times$ {Ly:g} $d_i$, $B_g/B_0$ = {B0z / B0x:.2f} ($\delta$ = {delta:g})"
OUT_DIR.mkdir(exist_ok=True)
runs = {r: RUN_ROOT / r for r in RUNS if (RUN_ROOT / r / "ConservedQuantities.txt").exists()}
for r in RUNS:
    if r not in runs:
        print(f"{r}: no ConservedQuantities.txt in {RUN_ROOT / r}, skipped")

# 1. cycle 0 ----------------------------------------------------------------
print("\n1. cycle 0 (Harris: ion share T_i/(T_i+T_e) = 0.833, J/curlB = 1)")
for name, run in runs.items():
    f = fields_files(run)[0][1]
    g = lambda k: read(f, k)
    ny = g("rho_0").shape[0] - 1
    jB = int(round(0.25 * ny))
    jz = sum(g(f"Jz_{s}") for s in range(ns))
    ji = sum(g(f"Jz_{s}") for s in range(ns) if qom[s] > 0)
    curl = -np.gradient(g("Bx"), Ly / ny, axis=0) / (4 * np.pi)
    drift = max(np.nanmax(np.sqrt(g(f"Jx_{s}") ** 2 + g(f"Jy_{s}") ** 2 + g(f"Jz_{s}") ** 2)
                          / np.where(np.abs(g(f"rho_{s}")) > 1e-12, np.abs(g(f"rho_{s}")), np.nan))
                for s in range(ns))
    print(f"  {name:26s} ion share {np.median(ji[jB] / jz[jB]):.3f}   J/curlB {np.median(jz[jB] / curl[jB]):.3f}   "
          f"max|By|/B0x {np.abs(g('By')).max() / B0x:.3f}   max drift {drift:.3g} c")

# 2. energy -----------------------------------------------------------------
print("\n2. energy change over the run, / E_tot(0)")
fig, ax = plt.subplots(len(runs), 3, figsize=(15, 3.6 * len(runs)), constrained_layout=True,
                       sharex=True, squeeze=False)
for row, (name, run) in enumerate(runs.items()):
    c = np.loadtxt(run / "ConservedQuantities.txt")
    t = c[:, 0] * dt * omega_ci
    K = np.array([c[:, 13 + 3 * s] for s in range(ns)])            # column 14 + 3 s (1-based)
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
    print(f"  {name:26s} cycles {int(c[0, 0])}..{int(c[-1, 0])}   total {(c[-1, 1] - E0) / E0:+.2e}   "
          f"electrons {(Ke[-1] - Ke[0]) / E0:+.2e}   ions {(Ki[-1] - Ki[0]) / E0:+.2e}")
ax[0, 0].set_title("kinetic energy change")
ax[0, 1].set_title("field energy change")
ax[0, 2].set_title("total energy change")
for a in ax[-1]:
    a.set_xlabel(r"$t\,\Omega_{ci}$")
fig.suptitle(title)
fig.savefig(OUT_DIR / "energy_vs_time.png", dpi=150)

# 3. div B ------------------------------------------------------------------
fig, ax = plt.subplots(figsize=(7, 4.5), constrained_layout=True)
for name, run in runs.items():
    files = [(cyc, f) for cyc, f in fields_files(run) if cyc > 0]
    if files:
        t = np.array([cyc for cyc, _ in files]) * dt * omega_ci
        mx = np.array([np.abs(read(f, "divB")).max() / B0x for _, f in files])
        ax.semilogy(t, np.maximum(mx, 1e-30), "o-", label=name)
ax.set_xlabel(r"$t\,\Omega_{ci}$")
ax.set_ylabel(r"max$|\nabla\cdot B|\ [B_{0x}/d_i]$")
ax.legend()
ax.set_title(title)
fig.savefig(OUT_DIR / "divB_vs_time.png", dpi=150)

# 4. J_z at the last output ---------------------------------------------------
fig, ax = plt.subplots(1, len(runs), figsize=(4.5 * len(runs), 7.5), constrained_layout=True, squeeze=False)
last = {name: fields_files(run)[-1] for name, run in runs.items()}
jz = {name: sum(read(f, f"Jz_{s}") for s in range(ns)) for name, (_, f) in last.items()}
vmax = max(np.abs(j).max() for j in jz.values())
for a, name in zip(ax[0], runs):
    im = a.imshow(jz[name], origin="lower", extent=[0, Lx, 0, Ly], cmap="RdBu_r", vmin=-vmax, vmax=vmax)
    a.set_title(rf"{name}, $t\,\Omega_{{ci}}$ = {last[name][0] * dt * omega_ci:.3f}", fontsize=9)
    a.set_xlabel(r"$x\,/\,d_i$")
ax[0, 0].set_ylabel(r"$y\,/\,d_i$")
fig.colorbar(im, ax=ax[0], shrink=0.8, label=r"$J_z$ (code units)")
fig.suptitle(title)
fig.savefig(OUT_DIR / "jz_last.png", dpi=150)

# 5. timing -------------------------------------------------------------------
print(f"\n3. timing ({nranks} ranks; from the Fields-file times, cycle 0 excluded)")
for name, run in runs.items():
    files = [(cyc, f.stat().st_mtime) for cyc, f in fields_files(run) if cyc > 0]
    if len(files) < 2:
        print(f"  {name:26s} fewer than two Fields files after cycle 0")
        continue
    cyc = np.array([c for c, _ in files], float)
    tim = np.array([m for _, m in files])
    per = np.diff(tim) / np.diff(cyc)                               # s per cycle in each interval
    s_cycle = np.median(per)
    # a particle dump is written after that cycle's Fields file -> next interval
    dump = [(int(cyc[i]), (per[i] - s_cycle) * (cyc[i + 1] - cyc[i]))
            for i in range(len(per)) if int(cyc[i]) % dump_every == 0]
    wall_h = PRODUCTION_CYCLES * s_cycle / 3600
    print(f"  {name:26s} {s_cycle:.3f} s/cycle   production: {wall_h:.0f} h wall, "
          f"{wall_h * nranks:.0f} core-h, {int(np.ceil(wall_h / WALL_LIMIT_H))} jobs of {WALL_LIMIT_H:g} h"
          + "".join(f"   particle dump at {c}: +{x:.0f} s" for c, x in dump))

print("\nwrote figures to", OUT_DIR)
