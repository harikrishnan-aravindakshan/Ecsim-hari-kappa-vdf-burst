"""Energy history of the three 500-cycle test runs from ConservedQuantities.txt.

Columns (1-based, header of the file): 2 total energy, 4 electric energy, 9 internal magnetic energy,
14 + 3 s kinetic energy of species s. Species 0, 2 electrons (sheet, background), 1, 3 ions.
All changes are normalised to the total energy at cycle 0, E0. t Omega_ci = cycle dt (q/m)_i B0x.

Figure 1 (energy_per_run.png): one row per run, kinetic energy change per species, field energy
change, total energy change.
Figure 2 (energy_overlay.png): electron and ion kinetic energy change of the three runs on one axis.

Run:  python3 fig_energy.py
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from ecsim_init import read_deck, title

# ---- paths ----------------------------------------------------------------------------
TESTS = Path("/Users/harikrishnanaravindakshan/Documents/Post-Doc-Work-Bochum/git-clones/"
             "Ecsim-hari-kappa-vdf-burst/tests/bg3_init_compare")
RUNS = {"DoubleHarris": TESTS / "run_DoubleHarris",
        "DivFree, Gaussian $A_z$ (58fbbae)": TESTS / "run_DoubleHarrisDivFree",
        r"DivFree, sech$^2$ $A_z$ (fbca682)": TESTS / "run_DoubleHarrisDivFree_v2"}
DECK = TESTS / "run_DoubleHarris.inp"
OUT_DIR = Path(__file__).resolve().parent.parent / "figures"
# ---------------------------------------------------------------------------------------

d = read_deck(DECK)
wci = abs(d["qom"][1]) * d["B0x"]
SPECIES = {0: "sheet electrons", 2: "background electrons", 1: "sheet ions", 3: "background ions"}
SCOL = {0: "C3", 2: "C1", 1: "C0", 3: "C9"}

data = {}
for name, run in RUNS.items():
    c = np.loadtxt(run / "ConservedQuantities.txt")
    t = c[:, 0] * d["dt"] * wci
    E0 = c[0, 1]
    K = {s: c[:, 13 + 3 * s] for s in range(4)}
    Ke, Ki = K[0] + K[2], K[1] + K[3]
    data[name] = dict(t=t, E0=E0, K=K, Ke=Ke, Ki=Ki, EB=c[:, 8], EE=c[:, 3], Et=c[:, 1])
    print(f"{name}: last cycle {int(c[-1, 0])}, t Omega_ci = {t[-1]:.3f}, E0 = {E0:.6e}")
    print(f"  total: step 0->1 {(c[1, 1] - E0) / E0:+.2e}, max|E(t) - E(1)|/E0 = {np.abs(c[1:, 1] - c[1, 1]).max() / E0:.2e}")
    print(f"  dK_e/E0 = {(Ke[-1] - Ke[0]) / E0:+.3e}, dK_i/E0 = {(Ki[-1] - Ki[0]) / E0:+.3e}, "
          f"dE_B/E0 = {(c[-1, 8] - c[0, 8]) / E0:+.3e}, dE_E/E0 = {(c[-1, 3] - c[0, 3]) / E0:+.3e}")
    print("  per species dK_s/E0: " + ", ".join(f"{s}: {(K[s][-1] - K[s][0]) / E0:+.3e}" for s in range(4)))
    print(f"  K_i(0) = {Ki[0]:.5e}, K_e(0) = {Ke[0]:.5e}; step 0->1: dK_i/E0 = {(Ki[1] - Ki[0]) / E0:+.2e}")

# ---- figure 1: one row per run ----------------------------------------------------------
fig, ax = plt.subplots(3, 3, figsize=(15, 10.5), constrained_layout=True, sharex=True)
for row, (name, v) in enumerate(data.items()):
    t, E0 = v["t"], v["E0"]
    for s in (0, 2, 1, 3):
        ax[row, 0].plot(t, (v["K"][s] - v["K"][s][0]) / E0, color=SCOL[s], label=SPECIES[s])
    ax[row, 1].plot(t, (v["EB"] - v["EB"][0]) / E0, "C2", label="magnetic")
    ax[row, 1].plot(t, (v["EE"] - v["EE"][0]) / E0, "C1", label="electric")
    ax[row, 2].plot(t, (v["Et"] - E0) / E0, "k", label="total")
    ax[row, 0].set_ylabel(f"{name}\n" + r"change / $E_{tot}(0)$", fontsize=9)
    for a in ax[row]:
        a.axhline(0, color="gray", lw=0.5)
        a.grid(alpha=0.3)
        a.legend(fontsize=7.5)
ax[0, 0].set_title("kinetic energy change per species")
ax[0, 1].set_title("field energy change")
ax[0, 2].set_title("total energy change")
for a in ax[2]:
    a.set_xlabel(r"$t\,\Omega_{ci}$")
fig.suptitle("Energy change, 500 cycles: " + title(d))
fig.savefig(OUT_DIR / "energy_per_run.png", dpi=150)

# ---- figure 2: electrons and ions of the three runs on one axis ------------------------
fig, ax = plt.subplots(1, 2, figsize=(12, 4.5), constrained_layout=True)
for k, (name, v) in enumerate(data.items()):
    ls = ["-", "--", ":"][k]
    ax[0].plot(v["t"], (v["Ke"] - v["Ke"][0]) / v["E0"], "C3", ls=ls, label=f"electrons, {name}")
    ax[0].plot(v["t"], (v["Ki"] - v["Ki"][0]) / v["E0"], "C0", ls=ls, label=f"ions, {name}")
    if k != 1:
        ax[1].plot(v["t"], (v["Ke"] - v["Ke"][0]) / v["E0"], "C3", ls=ls, label=f"electrons, {name}")
        ax[1].plot(v["t"], (v["Ki"] - v["Ki"][0]) / v["E0"], "C0", ls=ls, label=f"ions, {name}")
ax[0].set_title("all three runs")
ax[1].set_title("DoubleHarris and sech$^2$ DivFree only")
for a in ax:
    a.axhline(0, color="gray", lw=0.5)
    a.grid(alpha=0.3)
    a.set_xlabel(r"$t\,\Omega_{ci}$")
    a.set_ylabel(r"$\Delta K / E_{tot}(0)$")
    a.legend(fontsize=7)
fig.suptitle("Electron and ion kinetic energy change: " + title(d))
fig.savefig(OUT_DIR / "energy_overlay.png", dpi=150)
print("wrote", OUT_DIR / "energy_per_run.png", OUT_DIR / "energy_overlay.png")
