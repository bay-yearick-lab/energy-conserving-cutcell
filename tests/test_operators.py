"""Numerical validation of the cut-cell operator identities.

Each test sweeps several geometries (cylinder centre offsets that produce
different cut patterns and very small cut cells) and grid sizes.
"""

import numpy as np
import pytest
import scipy.sparse.linalg as spla

from cutcell.geometry import annulus, build_grid, disc_complement
from cutcell.operators import (
    convection,
    divergence,
    face_flux_from_streamfunction,
    gradient,
    laplacian,
)
from cutcell.verify import march

CASES = [
    (32, np.pi, np.pi, 1.0),
    (48, np.pi + 0.037, np.pi - 0.071, 0.93),
    (64, np.pi - 0.113, np.pi + 0.029, 1.21),
]


def _grid(n, xc, yc, r):
    return build_grid(disc_complement(xc, yc, r), 0.0, 0.0, 2.0 * np.pi, n)


def _psi(xc, yc, r):
    return lambda x, y: np.sin(x) * np.sin(y) * np.tanh(((x - xc) ** 2 + (y - yc) ** 2 - r**2) / r**2)


@pytest.mark.parametrize("n,xc,yc,r", CASES)
def test_geometric_conservation(n, xc, yc, r):
    """Cut-cell volumes sum to the fluid area and lie in [0, h^2]."""
    g = _grid(n, xc, yc, r)
    assert np.all(g.V >= 0.0) and np.all(g.V <= g.h**2 * (1 + 1e-12))
    exact = (2 * np.pi) ** 2 - np.pi * r**2
    assert abs(g.V.sum() - exact) / exact < 5e-3


@pytest.mark.parametrize("n,xc,yc,r", CASES)
def test_summation_by_parts(n, xc, yc, r):
    """Divergence is the negative adjoint of the gradient: D = -G^T."""
    g = _grid(n, xc, yc, r)
    D, G = divergence(g), gradient(g)
    assert abs(D + G.T).max() <= 1e-14 * abs(D).max()


@pytest.mark.parametrize("n,xc,yc,r", CASES)
def test_laplacian_symmetric_negative_definite(n, xc, yc, r):
    """L = D M^{-1} G is symmetric with strictly negative spectrum."""
    g = _grid(n, xc, yc, r)
    L = laplacian(g)
    assert abs(L - L.T).max() <= 1e-14 * abs(L).max()
    lam_max = spla.eigsh(L, k=1, which="LA", return_eigenvectors=False)[0]
    assert lam_max < 0.0


@pytest.mark.parametrize("n,xc,yc,r", CASES)
def test_convection_skew_symmetric(n, xc, yc, r):
    """Skew-symmetric convection: N + N^T = 0 for arbitrary cut-cell fluxes."""
    g = _grid(n, xc, yc, r)
    _, u, v = face_flux_from_streamfunction(g, _psi(xc, yc, r))
    N = convection(g, u, v, skew=True)
    assert abs(N + N.T).max() <= 1e-14 * abs(N).max()


@pytest.mark.parametrize("n,xc,yc,r", CASES)
def test_energy_conserved_by_convection(n, xc, yc, r):
    """Pure convection conserves (1/2) f^T V f to round-off over 200 steps."""
    g = _grid(n, xc, yc, r)
    _, u, v = face_flux_from_streamfunction(g, _psi(xc, yc, r))
    N, L = convection(g, u, v), laplacian(g)
    X, Y = np.meshgrid(g.xc, g.yc, indexing="ij")
    f0 = np.exp(-((X - 1.8) ** 2 + (Y - 1.8) ** 2) / 0.3)[g.active]
    e = march(g, N, L, f0, 0.0, 0.02, 200)
    assert abs(e[-1] - e[0]) / e[0] < 1e-12


@pytest.mark.parametrize("n,xc,yc,r", CASES)
def test_energy_decays_with_diffusion(n, xc, yc, r):
    """With diffusion the energy decreases monotonically (energy stability)."""
    g = _grid(n, xc, yc, r)
    _, u, v = face_flux_from_streamfunction(g, _psi(xc, yc, r))
    N, L = convection(g, u, v), laplacian(g)
    X, Y = np.meshgrid(g.xc, g.yc, indexing="ij")
    f0 = np.exp(-((X - 1.8) ** 2 + (Y - 1.8) ** 2) / 0.3)[g.active]
    e = march(g, N, L, f0, 1e-2, 0.02, 200)
    assert np.all(np.diff(e) <= 0.0)


def test_annulus_operators():
    """Identities also hold with two cut surfaces (concentric-cylinder geometry)."""
    g = build_grid(annulus(0.0, 0.0, 1.0, 2.0), -2.5, -2.5, 5.0, 48)
    D, G, L = divergence(g), gradient(g), laplacian(g)
    assert abs(D + G.T).max() <= 1e-14 * abs(D).max()
    assert abs(L - L.T).max() <= 1e-14 * abs(L).max()
    assert spla.eigsh(L, k=1, which="LA", return_eigenvectors=False)[0] < 0.0
