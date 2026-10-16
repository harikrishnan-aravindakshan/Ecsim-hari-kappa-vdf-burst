"""div B of the Case = DoubleHarris initial field, rebuilt in Python from the production bg3 deck.

B on nodes from the formula in initDoublePeriodicHarrisWithGaussianHumpPerturbation, centres by
interpN2C, div B by divC2N (the operator ECsim uses for its divB output). Also the continuous
divergence of the formula on the nodes, and the same numbers for the two DivFree versions.

Run:  python3 fig_divB_old_analytic.py
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from ecsim_init import read_deck, title, grids, init_b, div_c2n, PERT_X

# ---- paths ----------------------------------------------------------------------------
DECK = Path("/Users/harikrishnanaravindakshan/Documents/Post-Doc-Work-Bochum/PiD-Study/Simulation-2D/PiD/"
            "Adhikari-paper/fig1/Revision-1/DH6-maxwell_Bg3.inp")
OUT = Path(__file__).resolve().parent.parent / "figures" / "divB_old_analytic.png"
# ---------------------------------------------------------------------------------------

d = read_deck(DECK)
dx, dy, (xn, yn), _ = grids(d)
B0 = d["B0x"]

# discrete div B on the nodes, as ECsim computes it
b = init_b(d, "old")
div = div_c2n(b["bxc"], b["byc"], dx, dy) / B0
# the h5hut output holds (ny+1) x (nx+1) nodes: add the periodic copy row and column
full = np.zeros((d["nyc"] + 1, d["nxc"] + 1))
full[:-1, :-1] = div
full[-1, :-1] = div[0]
full[:, -1] = full[:, 0]
print(f"discrete divC2N, periodic nodes : max = {np.abs(div).max():.5e}, rms = {np.sqrt(np.mean(div**2)):.5e} [B0x/d_i]")
print(f"discrete, output layout (n+1)   : max = {np.abs(full).max():.5e}, rms = {np.sqrt(np.mean(full**2)):.5e}")

# continuous divergence of the formula, on the output nodes
Lx, Ly, delta = d["Lx"], d["Ly"], d["delta"]
a, kx, ky, ddx, ddy = PERT_X * B0, 2 * np.pi / Lx, np.pi / Ly, 8 * delta, 4 * delta
X, Y = np.meshgrid(np.linspace(0, Lx, d["nxc"] + 1), np.linspace(0, Ly, d["nyc"] + 1))


def div_one(xm, yb):
    h = np.exp(-(xm / ddx) ** 2 - (yb / ddy) ** 2)
    return a * ((kx - ky) * h * np.sin(kx * xm) * np.sin(ky * yb)
                + np.cos(kx * xm) * np.sin(ky * yb) * (2 * xm / ddx ** 2) * h
                - np.sin(kx * xm) * np.cos(ky * yb) * (2 * yb / ddy ** 2) * h)


an = (div_one(X - Lx / 4, Y - Ly / 4) - div_one(X - 3 * Lx / 4, Y - 3 * Ly / 4)) / B0
print(f"continuous formula on nodes     : max = {np.abs(an).max():.5e}, rms = {np.sqrt(np.mean(an**2)):.5e}")
for case in ("gauss", "sech2"):
    bb = init_b(d, case)
    dv = div_c2n(bb["bxc"], bb["byc"], dx, dy) / B0
    print(f"{case:5s}: divC2N max = {np.abs(dv).max():.2e} [B0x/d_i], psi0 = {bb['psi0']:.6g}")

# ---- figure ---------------------------------------------------------------------------
fig, ax = plt.subplots(1, 3, figsize=(13, 5.6), constrained_layout=True,
                       gridspec_kw={"width_ratios": [0.75, 1, 1]})
vmax = np.abs(full).max()
kw = dict(origin="lower", cmap="RdBu_r", vmin=-vmax, vmax=vmax)
im = ax[0].imshow(full, extent=[0, Lx, 0, Ly], **kw)
ax[0].set_title(f"discrete divC2N, full box\nmax = {vmax:.4e}, rms = {np.sqrt(np.mean(full**2)):.4e}", fontsize=9)
w = 8.0
for k, (arr, lab) in enumerate(((full, "discrete divC2N"), (an, "continuous formula"))):
    a_ = ax[k + 1]
    a_.imshow(arr, extent=[0, Lx, 0, Ly], **kw)
    a_.set_xlim(Lx / 4 - w, Lx / 4 + w)
    a_.set_ylim(Ly / 4 - w, Ly / 4 + w)
    a_.set_title(f"{lab}, lower X-line (zoom)\nmax = {np.abs(arr).max():.4e}", fontsize=9)
for a_ in ax:
    a_.plot([Lx / 4, 3 * Lx / 4], [Ly / 4, 3 * Ly / 4], "k+", ms=9)
    a_.set_xlabel(r"$x\,/\,d_i$")
ax[0].set_ylabel(r"$y\,/\,d_i$")
fig.colorbar(im, ax=ax, shrink=0.85, label=r"$\nabla\cdot B\ [B_{0x}/d_i]$")
fig.suptitle("Case = DoubleHarris, $t = 0$: " + title(d))
OUT.parent.mkdir(exist_ok=True)
fig.savefig(OUT, dpi=150)
print("wrote", OUT)
