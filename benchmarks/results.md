# Benchmark results

Hardware: Intel(R) Core(TM) Ultra 7 265F, single thread, Python 3.14.4, SciPy sparse (SuperLU).
Geometry and operator assembly are reference Python loops; the solve path is compiled.

| grid | active cells | cut cells | geometry (s) | assembly (s) | nnz (L + N) | LU factor (s) | LU memory (MB) | implicit step (ms) | CG iters (1e-8) | CG time (s) | CG iters, aligned square |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 64 x 64 | 3812 | 84 | 0.09 | 0.05 | 37960 | 0.037 | 3.7 | 1.02 | 228 | 0.02 | 222 |
| 128 x 128 | 15160 | 164 | 0.22 | 0.11 | 151280 | 0.064 | 22.1 | 1.86 | 454 | 0.03 | 439 |
| 256 x 256 | 60488 | 324 | 0.80 | 0.97 | 604240 | 1.373 | 113.2 | 19.23 | 890 | 0.35 | 873 |
