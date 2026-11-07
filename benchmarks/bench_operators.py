"""Cost of the cut-cell operators and of the implicit energy-conserving step.

    python benchmarks/bench_operators.py            # writes benchmarks/results.md

For each grid: operator assembly time, nonzeros, sparse LU factorization time
and fill (memory), cost per implicit-midpoint step, and conjugate-gradient
iteration counts for the SPD system -L x = b, compared with the same system
around a grid-aligned square body of similar size (no small cut cells).
"""

import os

for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

import platform  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402

import numpy as np  # noqa: E402
import scipy.sparse as sp  # noqa: E402
import scipy.sparse.linalg as spla  # noqa: E402

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from cutcell.geometry import build_grid  # noqa: E402
from cutcell.operators import convection, laplacian  # noqa: E402
from cutcell.verify import setup  # noqa: E402


def cpu_name() -> str:
    """CPU model string (Linux), falling back to the machine type."""
    try:
        with open("/proc/cpuinfo") as fh:
            for line in fh:
                if line.startswith("model name"):
                    return line.split(":", 1)[1].strip()
    except OSError:
        pass
    return platform.machine()


def cg_iterations(A, b, M=None, rtol=1e-8):
    """Number of CG iterations to reach the relative residual rtol."""
    count = [0]

    def cb(_):
        count[0] += 1

    spla.cg(A, b, rtol=rtol, maxiter=20000, M=M, callback=cb)
    return count[0]


def bench(n: int, dt: float = 0.02, steps: int = 20) -> dict:
    """Time one grid size."""
    t = time.perf_counter()
    g, u, v, f0 = setup(n)
    t_geom = time.perf_counter() - t

    t = time.perf_counter()
    L = laplacian(g)
    N = convection(g, u, v)
    t_asm = time.perf_counter() - t

    kappa = 1e-2
    V = sp.diags(g.V[g.active])
    A = -N + kappa * L
    t = time.perf_counter()
    lu = spla.splu((V - 0.5 * dt * A).tocsc())
    t_lu = time.perf_counter() - t
    rhs = (V + 0.5 * dt * A).tocsr()
    f = f0.copy()
    t = time.perf_counter()
    for _ in range(steps):
        f = lu.solve(rhs @ f)
    t_step = (time.perf_counter() - t) / steps

    S = (-L).tocsr()
    b = np.random.default_rng(0).standard_normal(S.shape[0])
    t = time.perf_counter()
    iters = cg_iterations(S, b)
    t_cg = time.perf_counter() - t

    # reference: grid-aligned square body, half-width 1 (faces on grid lines)
    g_sq = build_grid(lambda x, y: np.maximum(abs(x - np.pi), abs(y - np.pi)) - 1.0 + 0.0 * x,
                      0.0, 0.0, 2.0 * np.pi, n)
    S_sq = (-laplacian(g_sq)).tocsr()
    iters_sq = cg_iterations(S_sq, np.random.default_rng(0).standard_normal(S_sq.shape[0]))
    return {
        "n": n,
        "cells": int(g.active.sum()),
        "cut": int(g.mixed.sum()),
        "geom_s": t_geom,
        "asm_s": t_asm,
        "nnz": int(L.nnz + N.nnz),
        "lu_s": t_lu,
        "lu_mb": (lu.L.nnz + lu.U.nnz) * 12 / 1e6,
        "step_ms": 1e3 * t_step,
        "cg": iters,
        "cg_s": t_cg,
        "cg_square": iters_sq,
    }


def main():
    """Run the sweep and write the Markdown results table."""
    rows = [bench(n) for n in (64, 128, 256)]
    out = [
        "# Benchmark results",
        "",
        f"Hardware: {cpu_name()}, single thread, "
        f"Python {platform.python_version()}, SciPy sparse (SuperLU).",
        "Geometry and operator assembly are reference Python loops; the solve path is compiled.",
        "",
        "| grid | active cells | cut cells | geometry (s) | assembly (s) | nnz (L + N) | LU factor (s) "
        "| LU memory (MB) | implicit step (ms) | CG iters (1e-8) | CG time (s) | CG iters, aligned square |",
        "|---|---|---|---|---|---|---|---|---|---|---|---|",
    ]
    for r in rows:
        out.append(
            f"| {r['n']} x {r['n']} | {r['cells']} | {r['cut']} | {r['geom_s']:.2f} | {r['asm_s']:.2f} "
            f"| {r['nnz']} | {r['lu_s']:.3f} | {r['lu_mb']:.1f} | {r['step_ms']:.2f} | {r['cg']} "
            f"| {r['cg_s']:.2f} | {r['cg_square']} |"
        )
    text = "\n".join(out) + "\n"
    print(text)
    with open(os.path.join(os.path.dirname(__file__), "results.md"), "w") as fh:
        fh.write(text)


if __name__ == "__main__":
    main()
