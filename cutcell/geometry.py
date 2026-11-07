"""Cut-cell geometry on a uniform 2-D Cartesian grid.

The fluid region is described by a level set phi (phi > 0 in the fluid).
Face apertures and cell volumes are computed from phi sampled at grid nodes
with linear interpolation along each edge (marching squares), so each cell is
cut by at most one straight segment, as assumed by the discretization.

Index conventions (periodic in both directions):
    cell (i, j)        centre (x_i, y_j)
    Ax[i, j]           fluid length of the x-face between cells i and i+1
    Ay[i, j]           fluid length of the y-face between cells j and j+1
    V[i, j]            fluid area of cell (i, j)
"""

from dataclasses import dataclass

import numpy as np


@dataclass
class CutCellGrid:
    """Uniform periodic grid with cut-cell apertures and volumes."""

    x0: float
    y0: float
    h: float
    nx: int
    ny: int
    Ax: np.ndarray
    Ay: np.ndarray
    V: np.ndarray

    @property
    def xc(self) -> np.ndarray:
        """Cell-centre x coordinates, shape (nx,)."""
        return self.x0 + (np.arange(self.nx) + 0.5) * self.h

    @property
    def yc(self) -> np.ndarray:
        """Cell-centre y coordinates, shape (ny,)."""
        return self.y0 + (np.arange(self.ny) + 0.5) * self.h

    @property
    def full(self) -> np.ndarray:
        """Mask of full (uncut) cells."""
        return self.V >= self.h**2 * (1.0 - 1e-12)

    @property
    def mixed(self) -> np.ndarray:
        """Mask of mixed (cut) cells."""
        return (self.V > 0.0) & ~self.full

    @property
    def active(self) -> np.ndarray:
        """Mask of cells that contain fluid."""
        return self.V > 0.0


def _edge_fraction(pa: np.ndarray, pb: np.ndarray) -> np.ndarray:
    """Fluid fraction of an edge from level-set values at its two ends."""
    frac = np.where((pa > 0) & (pb > 0), 1.0, 0.0)
    cut = (pa > 0) != (pb > 0)
    with np.errstate(divide="ignore", invalid="ignore"):
        t = np.where(cut, np.maximum(pa, pb) / np.abs(pa - pb), 0.0)
    return np.where(cut, t, frac)


def _cell_area(p00, p10, p11, p01, h):
    """Fluid area of one square cell from its four corner level-set values.

    The polygon is built from the fluid corners and the linear edge crossings
    taken counter-clockwise, and its area is evaluated by the shoelace formula.
    """
    corners = [(0.0, 0.0, p00), (h, 0.0, p10), (h, h, p11), (0.0, h, p01)]
    pts = []
    for k in range(4):
        xa, ya, pa = corners[k]
        xb, yb, pb = corners[(k + 1) % 4]
        if pa > 0:
            pts.append((xa, ya))
        if (pa > 0) != (pb > 0):
            t = pa / (pa - pb)
            pts.append((xa + t * (xb - xa), ya + t * (yb - ya)))
    if len(pts) < 3:
        return 0.0
    xs = np.array([p[0] for p in pts])
    ys = np.array([p[1] for p in pts])
    return 0.5 * abs(np.dot(xs, np.roll(ys, -1)) - np.dot(ys, np.roll(xs, -1)))


def build_grid(phi, x0: float, y0: float, length: float, n: int) -> CutCellGrid:
    """Build an n x n periodic cut-cell grid on [x0, x0+L] x [y0, y0+L].

    phi(x, y) is a vectorized level set, positive in the fluid.
    """
    h = length / n
    xn = x0 + np.arange(n + 1) * h
    yn = y0 + np.arange(n + 1) * h
    X, Y = np.meshgrid(xn, yn, indexing="ij")
    P = phi(X, Y)  # node values, shape (n+1, n+1)

    # x-face between cell i and i+1 lies on node line x_{i+1}, spanning y_j..y_{j+1}
    Ax = h * _edge_fraction(P[1:, :-1], P[1:, 1:])
    # y-face between cell j and j+1 lies on node line y_{j+1}, spanning x_i..x_{i+1}
    Ay = h * _edge_fraction(P[:-1, 1:], P[1:, 1:])

    V = np.empty((n, n))
    for i in range(n):
        for j in range(n):
            V[i, j] = _cell_area(P[i, j], P[i + 1, j], P[i + 1, j + 1], P[i, j + 1], h)
    return CutCellGrid(x0, y0, h, n, n, Ax, Ay, V)


def disc_complement(xc: float, yc: float, r: float):
    """Level set of the fluid outside a solid disc."""
    return lambda x, y: np.hypot(x - xc, y - yc) - r


def annulus(xc: float, yc: float, r1: float, r2: float):
    """Level set of the fluid between two concentric circles (r1 < r < r2)."""

    def phi(x, y):
        r = np.hypot(x - xc, y - yc)
        return np.minimum(r - r1, r2 - r)

    return phi
