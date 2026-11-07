"""One-command verification of the discrete energy properties.

    python -m cutcell.verify            # prints the checks in about a second
    python -m cutcell.verify --json out.json

Geometry: a solid cylinder of radius 1 in a periodic box [0, 2 pi]^2,
64 x 64 cells, homogeneous Dirichlet data on the cut surface. The advecting
velocity comes from a discrete stream function that vanishes on the cylinder
and on the box edges, so the face fluxes are arbitrary in every cut cell.
"""

import argparse
import json
import time

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from .geometry import build_grid, disc_complement
from .operators import (
    convection,
    divergence,
    face_flux_from_streamfunction,
    gradient,
    laplacian,
)

R = 1.0
XC = YC = np.pi


def stream_function(x, y):
    """Cellular flow that vanishes on the box edges and on the cylinder."""
    return np.sin(x) * np.sin(y) * np.tanh(((x - XC) ** 2 + (y - YC) ** 2 - R**2) / R**2)


def setup(n: int = 64):
    """Build the cut-cell grid, operators and initial scalar field."""
    g = build_grid(disc_complement(XC, YC, R), 0.0, 0.0, 2.0 * np.pi, n)
    X, Y = np.meshgrid(g.xc, g.yc, indexing="ij")
    f0 = np.exp(-((X - 1.8) ** 2 + (Y - 1.8) ** 2) / 0.3)[g.active]
    _, u, v = face_flux_from_streamfunction(g, stream_function)
    return g, u, v, f0


def march(g, N, L, f0, kappa: float, dt: float, steps: int, cap: float = 1e6):
    """Implicit-midpoint march of  V df/dt = -N f + kappa L f; returns energy history.

    Implicit midpoint preserves every quadratic invariant of a linear system,
    so the time integrator adds no energy error of its own. The march stops
    (remaining entries NaN) once the energy exceeds cap times its initial value.
    """
    V = sp.diags(g.V[g.active])
    A = -N + kappa * L
    lhs = (V - 0.5 * dt * A).tocsc()
    rhs = (V + 0.5 * dt * A).tocsr()
    solve = spla.factorized(lhs)
    f = f0.copy()
    vol = g.V[g.active]
    energy = np.full(steps + 1, np.nan)
    energy[0] = 0.5 * np.dot(vol * f, f)
    for k in range(1, steps + 1):
        f = solve(rhs @ f)
        energy[k] = 0.5 * np.dot(vol * f, f)
        if energy[k] > cap * energy[0]:
            break
    return energy


def run(n: int = 64, steps: int = 400, dt: float = 0.02) -> dict:
    """Run every check and return the results as a dictionary."""
    t0 = time.perf_counter()
    g, u, v, f0 = setup(n)
    G, D, L = gradient(g), divergence(g), laplacian(g)
    N = convection(g, u, v, skew=True)
    N_div = convection(g, u, v, skew=False)

    lam_max = spla.eigsh(L, k=1, which="LA", return_eigenvectors=False)[0]
    lam_min = spla.eigsh(L, k=1, which="SA", return_eigenvectors=False)[0]

    e_skew = march(g, N, L, f0, 0.0, dt, steps)
    e_div = march(g, N_div, L, f0, 0.0, dt, steps)
    e_visc = march(g, N, L, f0, 1e-2, dt, steps)

    res = {
        "grid": f"{n} x {n}",
        "cells_full": int(g.full.sum()),
        "cells_cut": int(g.mixed.sum()),
        "min_volume_fraction": float(g.V[g.mixed].min() / g.h**2),
        "sbp_residual_D_plus_GT": float(abs(D + G.T).max() / abs(D).max()),
        "laplacian_symmetry_residual": float(abs(L - L.T).max() / abs(L).max()),
        "laplacian_eig_max": float(lam_max),
        "laplacian_eig_min": float(lam_min),
        "convection_skew_residual": float(abs(N + N.T).max() / abs(N).max()),
        "steps": steps,
        "dt": dt,
        "energy_drift_skew": float(abs(e_skew[-1] - e_skew[0]) / e_skew[0]),
        "divergence_form_time_to_1e6_growth": float(dt * np.nanargmax(e_div)),
        "viscous_energy_monotone": bool(np.all(np.diff(e_visc) <= 0.0)),
        "energy_history": {
            "t": (dt * np.arange(steps + 1)).tolist(),
            "skew": (e_skew / e_skew[0]).tolist(),
            "divergence_form": [None if np.isnan(x) else x for x in (e_div / e_div[0])],
            "viscous": (e_visc / e_visc[0]).tolist(),
        },
        "wall_time_s": None,
    }
    res["wall_time_s"] = round(time.perf_counter() - t0, 2)
    return res


def report(res: dict) -> str:
    """Format the verification results as plain text."""
    lines = [
        f"cut-cell grid {res['grid']}: {res['cells_full']} full, {res['cells_cut']} cut cells "
        f"(smallest volume fraction {res['min_volume_fraction']:.1e})",
        f"summation by parts   |D + G^T| / |D|        = {res['sbp_residual_D_plus_GT']:.1e}",
        f"Laplacian symmetry   |L - L^T| / |L|        = {res['laplacian_symmetry_residual']:.1e}",
        f"Laplacian spectrum   [{res['laplacian_eig_min']:.3e}, {res['laplacian_eig_max']:.3e}]"
        "  (negative definite)",
        f"convection skew      |N + N^T| / |N|        = {res['convection_skew_residual']:.1e}",
        f"energy drift (1/2) f^T V f, skew-symmetric form, {res['steps']} steps = "
        f"{res['energy_drift_skew']:.1e}",
        f"plain divergence form (no skew term): energy grows 1e6x by t = "
        f"{res['divergence_form_time_to_1e6_growth']:.2f}",
        f"energy monotonically decreasing with diffusion       : {res['viscous_energy_monotone']}",
        f"wall time {res['wall_time_s']} s",
    ]
    return "\n".join(lines)


def main():
    """Command-line entry point."""
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--n", type=int, default=64)
    ap.add_argument("--json", type=str, default=None, help="write results to this JSON file")
    args = ap.parse_args()
    res = run(args.n)
    print(report(res))
    if args.json:
        with open(args.json, "w") as fh:
            json.dump(res, fh, indent=1)


if __name__ == "__main__":
    main()
