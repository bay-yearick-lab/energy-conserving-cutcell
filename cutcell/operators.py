"""Volume-weighted cut-cell operators for the scalar advection-diffusion equation.

Each operator is assembled directly from its finite-volume formula in the
paper (Section 4, Tables 4.1-4.3), with homogeneous Dirichlet data on the cut
surface. The structural identities are then checked numerically, not imposed:

    D = -G^T                      (summation by parts)
    L = D M^{-1} G                (symmetric negative definite)
    N(u) + N(u)^T = 0             (skew-symmetric convection)

Unknowns are the active (fluid-containing) cells in row-major order; x- and
y-face unknowns are stacked as [x-faces; y-faces].
"""

import numpy as np
import scipy.sparse as sp

from .geometry import CutCellGrid


def _cell_index(g: CutCellGrid):
    idx = -np.ones((g.nx, g.ny), dtype=np.int64)
    act = g.active
    idx[act] = np.arange(int(act.sum()))
    return idx


def _avg_aperture(g: CutCellGrid):
    """Cell-centred interpolated apertures  bar{A}^x, bar{A}^y."""
    Abx = 0.5 * (np.roll(g.Ax, 1, axis=0) + g.Ax)
    Aby = 0.5 * (np.roll(g.Ay, 1, axis=1) + g.Ay)
    return Abx, Aby


def gradient(g: CutCellGrid) -> sp.csr_matrix:
    """Volume-weighted scalar gradient G (Table 4.1, Dirichlet).

    Row for the x-face between cells i and i+1:
        bar{A}^x_{i+1} f_{i+1} - bar{A}^x_i f_i
    """
    idx = _cell_index(g)
    Abx, Aby = _avg_aperture(g)
    nx, ny = g.nx, g.ny
    rows, cols, vals = [], [], []
    nfx = nx * ny
    for i in range(nx):
        ip = (i + 1) % nx
        for j in range(ny):
            jp = (j + 1) % ny
            fx = i * ny + j
            fy = nfx + i * ny + j
            for (ci, cj, s, A) in ((ip, j, 1.0, Abx), (i, j, -1.0, Abx)):
                if idx[ci, cj] >= 0:
                    rows.append(fx); cols.append(idx[ci, cj]); vals.append(s * A[ci, cj])
            for (ci, cj, s, A) in ((i, jp, 1.0, Aby), (i, j, -1.0, Aby)):
                if idx[ci, cj] >= 0:
                    rows.append(fy); cols.append(idx[ci, cj]); vals.append(s * A[ci, cj])
    return sp.csr_matrix((vals, (rows, cols)), shape=(2 * nfx, int(g.active.sum())))


def divergence(g: CutCellGrid) -> sp.csr_matrix:
    """Volume-weighted vector divergence D (Section 4.1.3, Dirichlet).

    Built in flux form  sum_a [ delta(A_a u_a) - C_a bar{u_a} ]  with the
    cut-surface normal  C_a = A_{a,i+1/2} - A_{a,i-1/2}.
    """
    idx = _cell_index(g)
    nx, ny = g.nx, g.ny
    nfx = nx * ny
    rows, cols, vals = [], [], []
    for i in range(nx):
        im = (i - 1) % nx
        for j in range(ny):
            r = idx[i, j]
            if r < 0:
                continue
            jm = (j - 1) % ny
            for (Ap, Am, fp, fm) in (
                (g.Ax[i, j], g.Ax[im, j], i * ny + j, im * ny + j),
                (g.Ay[i, j], g.Ay[i, jm], nfx + i * ny + j, nfx + i * ny + jm),
            ):
                C = Ap - Am
                # delta(A u) - C * (u_p + u_m) / 2
                rows += [r, r]
                cols += [fp, fm]
                vals += [Ap - 0.5 * C, -Am - 0.5 * C]
    return sp.csr_matrix((vals, (rows, cols)), shape=(int(g.active.sum()), 2 * nfx))


def staggered_mass(g: CutCellGrid) -> np.ndarray:
    """Staggered-cell volumes  bar{V}^a  on x- then y-faces."""
    Vx = 0.5 * (g.V + np.roll(g.V, -1, axis=0))
    Vy = 0.5 * (g.V + np.roll(g.V, -1, axis=1))
    return np.concatenate([Vx.ravel(), Vy.ravel()])


def laplacian(g: CutCellGrid) -> sp.csr_matrix:
    """Volume-weighted Laplacian L = D M^{-1} G."""
    G = gradient(g)
    D = divergence(g)
    m = staggered_mass(g)
    minv = np.where(m > 0, 1.0 / np.where(m > 0, m, 1.0), 0.0)
    return (D @ sp.diags(minv) @ G).tocsr()


def face_flux_from_streamfunction(g: CutCellGrid, psi) -> np.ndarray:
    """Face fluxes F_a = A_a u_a with (u, v) = (dpsi/dy, -dpsi/dx) on the MAC grid."""
    h = g.h
    xn = g.x0 + (np.arange(g.nx) + 1.0) * h  # node line right of cell i
    yn = g.y0 + (np.arange(g.ny) + 1.0) * h
    X, Y = np.meshgrid(xn, yn, indexing="ij")
    P = psi(X, Y)  # psi at node (i+1/2, j+1/2)
    u = (P - np.roll(P, 1, axis=1)) / h        # x-face (i+1/2, j)
    v = -(P - np.roll(P, 1, axis=0)) / h       # y-face (i, j+1/2)
    return np.concatenate([(g.Ax * u).ravel(), (g.Ay * v).ravel()]), u, v


def convection(g: CutCellGrid, u: np.ndarray, v: np.ndarray, skew: bool = True) -> sp.csr_matrix:
    """Volume-weighted scalar convection N(u) (Table 4.3, Dirichlet).

    Divergence form with central face interpolation,
        sum_a [ delta(A_a u_a bar{f}^a) - C_a w_a f / 2 ],   w_a = bar{u_a}^a,
    plus the skew-symmetrizing term  -f [cont] / 2  when skew=True, where
    [cont] = sum_a [ delta(A_a u_a) - C_a w_a ] is the local continuity residual.
    """
    idx = _cell_index(g)
    nx, ny = g.nx, g.ny
    rows, cols, vals = [], [], []
    for i in range(nx):
        im, ip = (i - 1) % nx, (i + 1) % nx
        for j in range(ny):
            r = idx[i, j]
            if r < 0:
                continue
            jm, jp = (j - 1) % ny, (j + 1) % ny
            diag = 0.0
            cont = 0.0
            for (Fp, Fm, Cw, nbp, nbm) in (
                (g.Ax[i, j] * u[i, j], g.Ax[im, j] * u[im, j],
                 (g.Ax[i, j] - g.Ax[im, j]) * 0.5 * (u[i, j] + u[im, j]),
                 (ip, j), (im, j)),
                (g.Ay[i, j] * v[i, j], g.Ay[i, jm] * v[i, jm],
                 (g.Ay[i, j] - g.Ay[i, jm]) * 0.5 * (v[i, j] + v[i, jm]),
                 (i, jp), (i, jm)),
            ):
                diag += 0.5 * Fp - 0.5 * Fm - 0.5 * Cw
                cont += Fp - Fm - Cw
                if idx[nbp] >= 0:
                    rows.append(r); cols.append(idx[nbp]); vals.append(0.5 * Fp)
                if idx[nbm] >= 0:
                    rows.append(r); cols.append(idx[nbm]); vals.append(-0.5 * Fm)
            if skew:
                diag -= 0.5 * cont
            rows.append(r); cols.append(r); vals.append(diag)
    n = int(g.active.sum())
    return sp.csr_matrix((vals, (rows, cols)), shape=(n, n))
