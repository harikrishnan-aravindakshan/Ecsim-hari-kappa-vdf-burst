"""Two numerical checks of the stencil argument (prints only, no figure).

1. divC2N(curlN2C(E)) for a random node field E = (E_x, E_y, E_z) on a periodic 2D grid:
   zero to round-off, so the B update B -= c dt curlN2C(E) cannot change the discrete div B.
2. max|divC2N B| of the initial field of the three cases on the 100 x 200 grid of
   tests/divfree_init (full double precision, unlike the 7-digit ascii output).

Run:  python3 check_stencils.py
"""
from pathlib import Path

import numpy as np

from ecsim_init import read_deck, grids, init_b, div_c2n, curl_n2c_of_az

# ---- paths ----------------------------------------------------------------------------
DECK_100 = Path("/Users/harikrishnanaravindakshan/Documents/Post-Doc-Work-Bochum/git-clones/"
                "Ecsim-hari-kappa-vdf-burst/tests/divfree_init/DH6_Bg3_old.inp")
# ---------------------------------------------------------------------------------------

# 1. random E on nodes, 2D (d/dz = 0): curlN2C gives B_x, B_y from E_z and B_z from E_x, E_y
rng = np.random.default_rng(1)
nx, ny, dx, dy = 128, 256, 0.25, 0.25
ex, ey, ez = rng.standard_normal((3, ny, nx))
bx, by = curl_n2c_of_az(ez, dx, dy)            # in-plane part of curlN2C(E)
# the B_z part, (dE_y/dx - dE_x/dy), does not enter div B in 2D
div = div_c2n(bx, by, dx, dy)
print(f"random E: max|curlN2C E| = {max(np.abs(bx).max(), np.abs(by).max()):.2e}, "
      f"max|divC2N curlN2C E| = {np.abs(div).max():.2e}")

# 2. initial div B on the 100 x 200 grid
d = read_deck(DECK_100)
dxx, dyy, _, _ = grids(d)
print(f"grid {d['nxc']} x {d['nyc']}:")
for case in ("old", "gauss", "sech2"):
    b = init_b(d, case)
    dv = div_c2n(b["bxc"], b["byc"], dxx, dyy) / d["B0x"]
    print(f"  {case:5s}: max|divC2N B| = {np.abs(dv).max():.2e} B0x/d_i, psi0 = {b['psi0']}")
