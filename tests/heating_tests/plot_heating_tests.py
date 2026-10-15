"""Electron heating tests, 500 cycles each (bg3 deck, reduced).

Figure 1 (figures/w0_test.png): kinetic energy change of the four species, Case = DoubleHarrisDivFree
  with the deck w0 (velocities read as current fractions), w0 = T_s/(Te+Ti), and the Harris species
  currents (deck w0 used as drift velocity, permanent fix). (The same test with
  Case = DoubleHarris, run w0fix/, is not used: its perturbation current loads ions at 125 c.)
Figure 2 (figures/uniform_ppc.png): relative kinetic energy change dK_s/K_s(0) of the four
  species in a uniform plasma (no current sheet) with 16 and 64 particles per cell.

Run:  python3 plot_heating_tests.py
"""
from pathlib import Path
import re

import numpy as np
import matplotlib.pyplot as plt

# ---- paths and settings -------------------------------------------------
HERE = Path(__file__).resolve().parent
W0_RUNS = {"w0 = 0.0036 -0.018 (deck)": HERE.parent / "bg3_init_compare" / "run_DoubleHarrisDivFree_v2",
           "w0 = 1/6 5/6": HERE / "w0fix_divfree",
           "deck w0, Harris currents (permanent fix)": HERE / "harris_currents"}
UNIFORM_RUNS = {"16 ppc": HERE / "uniform_ppc16", "64 ppc": HERE / "uniform_ppc64"}
DECK_SHEET = HERE / "w0fix_divfree.inp"
DECK_UNIFORM = HERE / "uniform_ppc16.inp"
OUT_DIR = HERE / "figures"
SPECIES = ["sheet electrons (0)", "sheet ions (1)", "background electrons (2)", "background ions (3)"]
COLORS = ["C3", "C0", "C1", "C2"]
# -------------------------------------------------------------------------


def deck_value(deck: Path, key: str) -> float:
    return float(re.search(rf"^\s*{key}\s*=\s*([-+0-9.eE]+)", deck.read_text(), re.M).group(1))


def kinetic(run: Path) -> tuple[np.ndarray, np.ndarray, float]:
    c = np.loadtxt(run / "ConservedQuantities.txt")
    K = np.array([c[:, 13 + 3 * s] for s in range(4)])          # column 14 + 3 s (1-based)
    return c[:, 0], K, c[0, 1]


OUT_DIR.mkdir(exist_ok=True)

# 1. w0 test --------------------------------------------------------------
dt, B0x, B0z = deck_value(DECK_SHEET, "dt"), deck_value(DECK_SHEET, "B0x"), deck_value(DECK_SHEET, "B0z")
Lx, Ly, delta = deck_value(DECK_SHEET, "Lx"), deck_value(DECK_SHEET, "Ly"), deck_value(DECK_SHEET, "delta")
fig, ax = plt.subplots(1, 3, figsize=(18, 4.8), constrained_layout=True, sharey=True)
for a, (name, run) in zip(ax, W0_RUNS.items()):
    cyc, K, E0 = kinetic(run)
    t = cyc * dt * B0x                                          # Omega_ci = B0x (code units)
    for s in range(4):
        a.plot(t, (K[s] - K[s, 0]) / E0, COLORS[s], label=SPECIES[s])
    a.axhline(0, color="gray", lw=0.5)
    a.set_title(name)
    a.set_xlabel(r"$t\,\Omega_{ci}$")
    a.legend(fontsize=8)
ax[0].set_ylabel(r"$\Delta K_s / E_{tot}(0)$")
fig.suptitle(rf"$L_x \times L_y$ = {Lx:g} $\times$ {Ly:g} $d_i$, $B_g/B_0$ = {B0z / B0x:.2f} ($\delta$ = {delta:g}), Case = DoubleHarrisDivFree")
fig.savefig(OUT_DIR / "w0_test.png", dpi=150)

# 2. uniform plasma -------------------------------------------------------
dt_u, B0z_u = deck_value(DECK_UNIFORM, "dt"), deck_value(DECK_UNIFORM, "B0z")
Lx_u, Ly_u = deck_value(DECK_UNIFORM, "Lx"), deck_value(DECK_UNIFORM, "Ly")
fig, ax = plt.subplots(1, 2, figsize=(13, 4.8), constrained_layout=True, sharey=True)
for a, (name, run) in zip(ax, UNIFORM_RUNS.items()):
    cyc, K, _ = kinetic(run)
    t = cyc * dt_u * B0z_u                                      # Omega_ci of the uniform field B0z
    for s in range(4):
        a.plot(t, (K[s] - K[s, 0]) / K[s, 0], COLORS[s], label=SPECIES[s])
    a.axhline(0, color="gray", lw=0.5)
    a.set_title(name)
    a.set_xlabel(r"$t\,\Omega_{ci}$ (with $B_z$)")
    a.legend(fontsize=8)
ax[0].set_ylabel(r"$\Delta K_s / K_s(0)$")
fig.suptitle(rf"Uniform plasma, $L_x \times L_y$ = {Lx_u:g} $\times$ {Ly_u:g} $d_i$, $B_z$ = {B0z_u:.4f}, no current sheet")
fig.savefig(OUT_DIR / "uniform_ppc.png", dpi=150)

# numbers -----------------------------------------------------------------
print("w0 test, dK_s / E_tot(0) at the last cycle:")
for name, run in W0_RUNS.items():
    cyc, K, E0 = kinetic(run)
    print(f"  {name:28s}", "  ".join(f"{(K[s, -1] - K[s, 0]) / E0:+.2e}" for s in range(4)))
print("uniform plasma, dK_s / K_s(0) at the last cycle:")
for name, run in UNIFORM_RUNS.items():
    cyc, K, _ = kinetic(run)
    print(f"  {name:8s}", "  ".join(f"{(K[s, -1] - K[s, 0]) / K[s, 0]:+.2e}" for s in range(4)))
print("wrote", OUT_DIR)
