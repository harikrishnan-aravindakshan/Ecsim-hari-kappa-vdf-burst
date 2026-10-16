"""Perturbation field, perturbation current and particle-loader drift for the three initialisations.

All quantities are rebuilt in Python with the ECsim stencils (ecsim_init.py); the rebuilt node B
agrees with the cycle-0 output of the test runs to round-off (checked and printed below).

Loader drift of species s (EMfields3D::getUzs_rs(grid, x, y, z, is)):
    w_s = J_zs / (rho_s + 1e-10 sign(q_s)),   J_zs = w0[s] c (curlC2N B)_z / 4 pi   (CurrentFromAmpere)
Particles are created only where |rho_s| > 1e-20 (AssignParticleFluidSymmetry).

Run:  python3 fig_perturbation_profiles.py
"""
from pathlib import Path

import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from ecsim_init import read_deck, title, grids, init_b, curlz_c2n, loader_drift_z, sheet_density

# ---- paths ----------------------------------------------------------------------------
TESTS = Path("/Users/harikrishnanaravindakshan/Documents/Post-Doc-Work-Bochum/git-clones/"
             "Ecsim-hari-kappa-vdf-burst/tests/bg3_init_compare")
DECK = TESTS / "run_DoubleHarris.inp"                  # 200 x 400 cells
CYCLE0 = {"old": TESTS / "run_DoubleHarris/DoubleHarris-Fields_000000.h5",
          "gauss": TESTS / "run_DoubleHarrisDivFree/DoubleHarris-Fields_000000.h5",
          "sech2": TESTS / "run_DoubleHarrisDivFree_v2/DoubleHarris-Fields_000000.h5"}
PROD_DECK = Path("/Users/harikrishnanaravindakshan/Documents/Post-Doc-Work-Bochum/PiD-Study/Simulation-2D/"
                 "PiD/Adhikari-paper/fig1/Revision-1/DH6-maxwell_Bg3.inp")   # 800 x 1600 cells
OUT = Path(__file__).resolve().parent.parent / "figures" / "perturbation_profiles.png"
# ---------------------------------------------------------------------------------------

LABEL = {"old": "DoubleHarris", "gauss": "DivFree, Gaussian $A_z$ (58fbbae)",
         "sech2": r"DivFree, sech$^2$ $A_z$ (fbca682)"}
COLOR = {"old": "C0", "gauss": "C1", "sech2": "C2"}

d = read_deck(DECK)
B0, delta = d["B0x"], d["delta"]
dx, dy, (xn, yn), (xc, yc) = grids(d)
i0 = int(round(0.25 * d["Lx"] / dx))          # node column at the lower X-line, x = Lx/4
ic = i0 - 1                                   # centre column just left of it (x = Lx/4 - dx/2)
j0 = int(round(0.25 * d["Ly"] / dy))          # node row at the lower sheet centre
win = (yn[:, 0] > 0.25 * d["Ly"] - 12) & (yn[:, 0] < 0.25 * d["Ly"] + 12)

# ---- check against the run output -----------------------------------------------------
B = {c: init_b(d, c) for c in LABEL}
for c, f in CYCLE0.items():
    with h5py.File(f, "r") as h:
        bx = np.array(h["Step#0/Block/Bx/0"])[0][:-1, :-1]
        by = np.array(h["Step#0/Block/By/0"])[0][:-1, :-1]
    err = max(np.abs(bx - B[c]["bxn"]).max(), np.abs(by - B[c]["byn"]).max()) / B0
    print(f"{c:5s}: rebuilt node B vs cycle-0 output: max diff = {err:.1e} B0x, psi0 = {B[c]['psi0']}")

# ---- loader drift table, run grid and production grid ---------------------------------
for name, dd in (("run grid", d), ("production grid", read_deck(PROD_DECK))):
    for c in LABEL:
        bb = init_b(dd, c)
        for s in (0, 1):
            w, jz, rho = loader_drift_z(dd, bb, s)
            m = np.abs(rho) > 1e-20
            print(f"{name:16s} {c:5s} species {s}: max|w| (code) = {np.abs(w[m]).max():.3e} c,"
                  f"  max|J/rho| without the 1e-10 = {np.abs(jz[m] / rho[m]).max():.3e} c")

# ---- figure ---------------------------------------------------------------------------
fig, ax = plt.subplots(2, 3, figsize=(15, 8.5), constrained_layout=True)
y = yn[win, 0] - 0.25 * d["Ly"]
yc_ = yc[win, 0] - 0.25 * d["Ly"]
rho1 = sheet_density(d, 1)
for c in LABEL:
    b = B[c]
    kw = dict(color=COLOR[c], label=LABEL[c])
    ax[0, 0].plot(yc_, b["pbxc"][win, ic] / B0, **kw)
    ax[0, 1].plot(xc[j0, :] - 0.25 * d["Lx"], b["pbyc"][j0, :] / B0, **kw)
    jp = curlz_c2n(b["pbxc"], b["pbyc"], dx, dy)                # (curl B_pert)_z on nodes
    ax[0, 2].plot(y, jp[win, i0] / (B0 / delta), **kw)
    ax[1, 0].semilogy(y, np.abs(jp[win, i0]) / (B0 / delta), **kw)
    w, _, _ = loader_drift_z(d, b, 1)
    ax[1, 1].semilogy(y, np.abs(w[win, i0]), **kw)
    ax[1, 2].semilogy(y, np.abs(w[win, :]).max(axis=1), **kw)
ax[1, 0].semilogy(y, rho1[win, i0] * 4 * np.pi, "k--", label=r"sheet density $4\pi\rho_1$")
ax[1, 0].axhline(4 * np.pi * 1e-10, color="gray", ls=":", lw=1)
ax[1, 0].text(-11.5, 4 * np.pi * 1e-10 * 2, r"$4\pi \times 10^{-10}$ (loader regulariser)", fontsize=8, color="gray")
for a in ax[1, 1:]:
    a.axhline(1.0, color="k", lw=0.8, ls=":")
    a.text(-11.5, 1.4, "c", fontsize=9)
ax[0, 0].set_title(r"$\delta B_x$ at $x = L_x/4$ (X-line) [$B_{0x}$]", fontsize=10)
ax[0, 1].set_title(r"$\delta B_y$ along the sheet centre $y = L_y/4$ [$B_{0x}$]", fontsize=10)
ax[0, 2].set_title(r"perturbation current $(\nabla\times\delta B)_z$ at $x = L_x/4$ [$B_{0x}/\delta$]", fontsize=10)
ax[1, 0].set_title(r"$|(\nabla\times\delta B)_z|$ [$B_{0x}/\delta$] and sheet density, $x = L_x/4$", fontsize=10)
ax[1, 1].set_title(r"sheet-ion loader drift $|w_1|$ at $x = L_x/4$ [c]", fontsize=10)
ax[1, 2].set_title(r"sheet-ion loader drift, $\max_x |w_1|$ [c]", fontsize=10)
for a in ax.flat:
    a.grid(alpha=0.3)
for a in (ax[0, 0], ax[0, 2], ax[1, 0], ax[1, 1], ax[1, 2]):
    a.set_xlabel(r"$(y - L_y/4)\,/\,d_i$")
ax[0, 1].set_xlabel(r"$(x - L_x/4)\,/\,d_i$")
ax[1, 0].set_ylim(1e-30, 10)
ax[1, 0].legend(fontsize=7.5, loc="lower center")
ax[0, 1].legend(fontsize=8)
fig.suptitle("Initial perturbation, lower sheet, $t = 0$: " + title(d))
fig.savefig(OUT, dpi=150)
print("wrote", OUT)
