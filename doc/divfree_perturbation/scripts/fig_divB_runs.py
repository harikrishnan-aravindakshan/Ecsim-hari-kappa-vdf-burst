"""div B in the three 500-cycle test runs: maps at the last output and max|div B|, rms vs time.

divB is the ECsim output (Step#0/Block/divB/0, divC2N of the centre B, on nodes). The cycle-0
output holds the zero-initialised array (divB is computed only inside the cycle loop), so the
time series starts at cycle 50.

Run:  python3 fig_divB_runs.py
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
OUT = Path(__file__).resolve().parent.parent / "figures" / "divB_runs.png"
# ---------------------------------------------------------------------------------------

d = read_deck(DECK)
B0, wci = d["B0x"], abs(d["qom"][1]) * d["B0x"]


def read(f, name):
    with h5py.File(f, "r") as h:
        return np.array(h["Step#0/Block"][name]["0"])[0]


fig = plt.figure(figsize=(15, 5.8), constrained_layout=True)
gs = fig.add_gridspec(1, 4, width_ratios=[1, 1, 1, 1.7])
for k, (name, run) in enumerate(RUNS.items()):
    files = sorted(run.glob("DoubleHarris-Fields_*.h5"))
    cyc = np.array([int(f.stem.split("_")[-1]) for f in files])
    mx, rms = [], []
    for f in files:
        dv = read(f, "divB")[:-1, :-1] / B0          # drop the periodic copy row/column
        mx.append(np.abs(dv).max())
        rms.append(np.sqrt(np.mean(dv ** 2)))
    mx, rms = np.array(mx), np.array(rms)
    print(f"{name}: cycle 0 max = {mx[0]:.1e} (unfilled); cycles {cyc[1]}..{cyc[-1]}: "
          f"max {mx[1]:.3e} .. {mx[-1]:.3e}, rms {rms[1]:.3e} .. {rms[-1]:.3e}")
    dlast = read(files[-1], "divB") / B0
    a = fig.add_subplot(gs[0, k])
    v = np.abs(dlast).max()
    im = a.imshow(dlast, origin="lower", extent=[0, d["Lx"], 0, d["Ly"]], cmap="RdBu_r", vmin=-v, vmax=v)
    fig.colorbar(im, ax=a, shrink=0.75, format="%.1e")
    a.set_title(f"{name}\n" + rf"$t\,\Omega_{{ci}}$ = {cyc[-1] * d['dt'] * wci:.2f}, max = {v:.1e}", fontsize=8.5)
    a.set_xlabel(r"$x\,/\,d_i$")
    if k == 0:
        a.set_ylabel(r"$y\,/\,d_i$")
    t = cyc[1:] * d["dt"] * wci
    if k == 0:
        axt = fig.add_subplot(gs[0, 3])
    axt.semilogy(t, mx[1:], "o-", color=f"C{k}", label=f"{name}: max")
    axt.semilogy(t, rms[1:], "s--", color=f"C{k}", ms=4, label="rms")
axt.set_xlabel(r"$t\,\Omega_{ci}$")
axt.set_ylabel(r"$|\nabla\cdot B|\ [B_{0x}/d_i]$")
axt.set_ylim(1e-17, 1e-1)
axt.legend(fontsize=7.5, loc="center right")
axt.set_title(r"max and rms of $\nabla\cdot B$ (output every 50 cycles)", fontsize=9)
fig.suptitle(r"$\nabla\cdot B$ ($B_{0x}/d_i$) in the test runs: " + title(d))
fig.savefig(OUT, dpi=150)
print("wrote", OUT)
