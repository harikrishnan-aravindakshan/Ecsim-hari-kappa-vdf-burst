"""Total particle current J_z (sum over species) at the last field output of the three test runs.

Row 1: full box. Row 2: zoom around the lower X-line (x, y) = (Lx/4, Ly/4).
Also prints the Ampere current of the initial field and the particle J_z at cycle 0.

Run:  python3 fig_jz_maps.py
"""
from pathlib import Path

import h5py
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
OUT = Path(__file__).resolve().parent.parent / "figures" / "jz_maps.png"
ZOOM = 10.0                                    # half width of the zoom window [d_i]
# ---------------------------------------------------------------------------------------

d = read_deck(DECK)
wci = abs(d["qom"][1]) * d["B0x"]
J0 = d["B0x"] / (4 * np.pi * d["delta"])       # Harris peak current c B0x / (4 pi delta), c = 1


def jz_total(f):
    with h5py.File(f, "r") as h:
        return sum(np.array(h["Step#0/Block"][f"Jz_{s}"]["0"])[0] for s in range(len(d["qom"])))


maps = {}
for name, run in RUNS.items():
    files = sorted(run.glob("DoubleHarris-Fields_*.h5"))
    j0 = jz_total(files[0])
    maps[name] = (int(files[-1].stem.split("_")[-1]), jz_total(files[-1]))
    print(f"{name}: particle J_z at cycle 0: max|J_z| = {np.abs(j0).max() / J0:.3f} J0; "
          f"cycle {maps[name][0]}: min J_z = {maps[name][1].min() / J0:.3f} J0, max = {maps[name][1].max() / J0:.3f} J0"
          f"   (J0 = c B0x / 4 pi delta = {J0:.3e})")

v = max(np.abs(j).max() for _, j in maps.values()) / J0
fig, ax = plt.subplots(2, 3, figsize=(13, 9.5), constrained_layout=True,
                       gridspec_kw={"height_ratios": [2.2, 1]})
for k, (name, (cyc, j)) in enumerate(maps.items()):
    for row in (0, 1):
        a = ax[row, k]
        im = a.imshow(j / J0, origin="lower", extent=[0, d["Lx"], 0, d["Ly"]], cmap="RdBu_r", vmin=-v, vmax=v,
                      aspect="equal")
        a.set_xlabel(r"$x\,/\,d_i$")
        if row == 1:
            a.set_xlim(d["Lx"] / 4 - ZOOM, d["Lx"] / 4 + ZOOM)
            a.set_ylim(d["Ly"] / 4 - ZOOM / 2, d["Ly"] / 4 + ZOOM / 2)
            a.plot(d["Lx"] / 4, d["Ly"] / 4, "k+", ms=9)
            a.set_aspect("auto")
    ax[0, k].set_title(f"{name}\n" + rf"cycle {cyc}, $t\,\Omega_{{ci}}$ = {cyc * d['dt'] * wci:.2f}", fontsize=9)
ax[0, 0].set_ylabel(r"$y\,/\,d_i$")
ax[1, 0].set_ylabel(r"$y\,/\,d_i$")
fig.colorbar(im, ax=ax, shrink=0.6, label=r"particle $J_z$ / ($c B_{0x}/4\pi\delta$)")
fig.suptitle("Total particle current $J_z$ at the last output: " + title(d))
fig.savefig(OUT, dpi=150)
print("wrote", OUT)
