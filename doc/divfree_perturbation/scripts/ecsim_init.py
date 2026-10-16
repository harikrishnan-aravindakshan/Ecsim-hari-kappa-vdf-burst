"""Python copy of the ECsim 2D initial magnetic field for Case = DoubleHarris and DoubleHarrisDivFree.

Used by the figure scripts in this folder; it does not write anything.

Grid: periodic in x and y, nx * ny cells. Node (i, j) sits at (i dx, j dy), centre (i, j) at
((i + 1/2) dx, (j + 1/2) dy), so centre i lies between nodes i and i + 1, as in Grid3DCU.
Arrays are indexed [j, i] (y first), like the h5hut output.

The stencils are the z-invariant reduction of the Grid3DCU operators (the 4-point averages
over the transverse node or centre pairs become 2-point averages):
    curlN2C : node vector -> centre vector
    curlC2N : centre vector -> node vector
    divC2N  : centre vector -> node scalar
    interpN2C, interpC2N : 4-point averages
"""
from pathlib import Path
import re

import numpy as np

PERT_X = 0.2          # pertX in both init functions
SMALL = 1e-10         # "small" in EMfields3D::getU*s_rs(grid, x, y, z, is)
FOUR_PI = 4.0 * np.pi


# ---- deck ---------------------------------------------------------------------------
def read_deck(path: Path) -> dict:
    """The deck values needed here: Lx, Ly, nxc, nyc, delta, B0x, B0z, dt, qom, w0, rhoINIT."""
    text = Path(path).read_text()

    def one(key):
        return float(re.search(rf"^\s*{key}\s*=\s*([-+0-9.eE]+)", text, re.M).group(1))

    def many(key):
        line = re.search(rf"^\s*{key}\s*=([^#\n]*)", text, re.M).group(1)
        return [float(v) for v in line.split()]

    d = {k: one(k) for k in ("Lx", "Ly", "delta", "B0x", "B0z", "dt")}
    d["nxc"], d["nyc"] = int(one("nxc")), int(one("nyc"))
    d["qom"], d["w0"], d["rhoINIT"] = many("qom"), many("w0"), many("rhoINIT")
    return d


def title(d: dict) -> str:
    """Plot title from the deck: box, guide field, sheet half-thickness."""
    return (rf"$L_x \times L_y$ = {d['Lx']:g} $\times$ {d['Ly']:g} $d_i$, "
            rf"$B_g/B_0$ = {d['B0z'] / d['B0x']:.2f}, $\delta$ = {d['delta']:g} $d_i$, "
            rf"{d['nxc']} $\times$ {d['nyc']} cells")


# ---- stencils (periodic) ------------------------------------------------------------
def _sx(a, k=1):
    return np.roll(a, -k, axis=1)


def _sy(a, k=1):
    return np.roll(a, -k, axis=0)


def curl_n2c_of_az(az, dx, dy):
    """(B_x, B_y) on centres = curlN2C of (0, 0, A_z) on nodes."""
    bx = 0.5 * ((_sy(az) - az) + (_sx(_sy(az)) - _sx(az))) / dy
    by = -0.5 * ((_sx(az) - az) + (_sx(_sy(az)) - _sy(az))) / dx
    return bx, by


def div_c2n(bx, by, dx, dy):
    """divC2N: node (i, j) uses centres i-1, i and j-1, j."""
    dbx = 0.5 * ((bx - _sx(bx, -1)) + (_sy(bx, -1) - _sx(_sy(bx, -1), -1))) / dx
    dby = 0.5 * ((by - _sy(by, -1)) + (_sx(by, -1) - _sx(_sy(by, -1), -1))) / dy
    return dbx + dby


def curlz_c2n(bx, by, dx, dy):
    """z component of curlC2N on nodes."""
    dbydx = 0.5 * ((by - _sx(by, -1)) + (_sy(by, -1) - _sx(_sy(by, -1), -1))) / dx
    dbxdy = 0.5 * ((bx - _sy(bx, -1)) + (_sx(bx, -1) - _sx(_sy(bx, -1), -1))) / dy
    return dbydx - dbxdy


def interp_n2c(a):
    return 0.25 * (a + _sx(a) + _sy(a) + _sx(_sy(a)))


def interp_c2n(a):
    return 0.25 * (a + _sx(a, -1) + _sy(a, -1) + _sx(_sy(a, -1), -1))


# ---- initial fields -----------------------------------------------------------------
def grids(d: dict):
    nx, ny = d["nxc"], d["nyc"]
    dx, dy = d["Lx"] / nx, d["Ly"] / ny
    xn, yn = np.meshgrid(np.arange(nx) * dx, np.arange(ny) * dy)
    xc, yc = xn + 0.5 * dx, yn + 0.5 * dy
    return dx, dy, (xn, yn), (xc, yc)


def harris_bx(y, d):
    yb, yt = (y - 0.25 * d["Ly"]) / d["delta"], (y - 0.75 * d["Ly"]) / d["delta"]
    return d["B0x"] * (-1.0 + np.tanh(yb) - np.tanh(yt))


def old_perturbation(x, y, d):
    """(dB_x, dB_y) of initDoublePeriodicHarrisWithGaussianHumpPerturbation at points (x, y)."""
    Lx, Ly, delta = d["Lx"], d["Ly"], d["delta"]
    a = PERT_X * d["B0x"]
    ddx, ddy = 8.0 * delta, 4.0 * delta
    xm, xs = x - 0.25 * Lx, x - 0.75 * Lx
    yb, yt = y - 0.25 * Ly, y - 0.75 * Ly
    hb = np.exp(-(xm / ddx) ** 2 - (yb / ddy) ** 2)
    ht = np.exp(-(xs / ddx) ** 2 - (yt / ddy) ** 2)
    kx, ky = 2 * np.pi / Lx, np.pi / Ly
    dbx = -a * hb * np.cos(kx * xm) * np.sin(ky * yb) + a * ht * np.cos(kx * xs) * np.sin(ky * yt)
    dby = a * hb * np.sin(kx * xm) * np.cos(ky * yb) - a * ht * np.sin(kx * xs) * np.cos(ky * yt)
    return dbx, dby


def az_shape(x, y, d, version: str):
    """A_z / psi0 on nodes: 'gauss' = commit 58fbbae, 'sech2' = commit fbca682."""
    Lx, Ly, delta = d["Lx"], d["Ly"], d["delta"]
    ddx, ddy = 8.0 * delta, 4.0 * delta
    xm, xs = x - 0.25 * Lx, x - 0.75 * Lx
    yb, yt = y - 0.25 * Ly, y - 0.75 * Ly
    kx, ky = 2 * np.pi / Lx, np.pi / Ly
    if version == "gauss":
        hb = np.exp(-(xm / ddx) ** 2 - (yb / ddy) ** 2)
        ht = np.exp(-(xs / ddx) ** 2 - (yt / ddy) ** 2)
        return hb * np.cos(kx * xm) * np.cos(ky * yb) - ht * np.cos(kx * xs) * np.cos(ky * yt)
    if version == "sech2":
        return (np.exp(-(xm / ddx) ** 2) * np.cos(kx * xm) / np.cosh(yb / delta) ** 2
                - np.exp(-(xs / ddx) ** 2) * np.cos(kx * xs) / np.cosh(yt / delta) ** 2)
    raise ValueError(version)


def init_b(d: dict, case: str):
    """B_x, B_y on centres and nodes for case in {'old', 'gauss', 'sech2'}; also psi0 (None for old).

    old   : nodes analytic, centres = interpN2C(nodes)            (DoubleHarris)
    gauss : centres = Harris + psi0 curlN2C(A_z), psi0 -> max|B_pert| = pertX B0x  (58fbbae)
    sech2 : same with the sech^2 A_z, psi0 -> max|dB_y| = DoubleHarris max|dB_y|   (fbca682)
    """
    dx, dy, (xn, yn), (xc, yc) = grids(d)
    if case == "old":
        pbx, pby = old_perturbation(xn, yn, d)
        bxn, byn = harris_bx(yn, d) + pbx, pby
        return dict(bxc=interp_n2c(bxn), byc=interp_n2c(byn), bxn=bxn, byn=byn, psi0=None,
                    pbxc=interp_n2c(pbx), pbyc=interp_n2c(pby))
    pbx, pby = curl_n2c_of_az(az_shape(xn, yn, d, case), dx, dy)
    if case == "gauss":
        psi0 = PERT_X * d["B0x"] / np.sqrt(pbx ** 2 + pby ** 2).max()
    else:
        psi0 = np.abs(old_perturbation(xn, yn, d)[1]).max() / np.abs(pby).max()
    bxc, byc = harris_bx(yc, d) + psi0 * pbx, psi0 * pby
    return dict(bxc=bxc, byc=byc, bxn=interp_c2n(bxc), byn=interp_c2n(byc), psi0=psi0,
                pbxc=psi0 * pbx, pbyc=psi0 * pby)


def sheet_density(d: dict, s: int):
    """rhons of species s on nodes (sheet species 0, 1 drift; 2, 3 uniform background)."""
    _, _, (xn, yn), _ = grids(d)
    sign = np.sign(d["qom"][s])
    if s in (0, 1):
        yb, yt = (yn - 0.25 * d["Ly"]) / d["delta"], (yn - 0.75 * d["Ly"]) / d["delta"]
        return sign * d["rhoINIT"][s] * (1 / np.cosh(yb) ** 2 + 1 / np.cosh(yt) ** 2) / FOUR_PI
    return sign * d["rhoINIT"][s] * np.ones_like(xn) / FOUR_PI


def loader_drift_z(d: dict, b: dict, s: int):
    """w_s = J_zs / (rho_s + small sign(qom)) on nodes, J_zs = w0[s] c (curlC2N B)_z / 4 pi (c = 1)."""
    dx, dy, _, _ = grids(d)
    jz = d["w0"][s] * curlz_c2n(b["bxc"], b["byc"], dx, dy) / FOUR_PI
    rho = sheet_density(d, s)
    return jz / (rho + SMALL * np.sign(d["qom"][s])), jz, rho
