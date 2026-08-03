# Eulerian grid baseline for Example 4

This directory contains a self-contained traditional solver for all four cases
of paper Example 4. It does not call the RaNN implementation.

The two level-set equations

```text
phi_t + p phi_x + (p^2/2 - V(x)) phi_z - V_x(x) phi_p = 0
```

are advanced on a fixed `(x,z,p)` grid by a backward-Euler implicit upwind
scheme with directional splitting. Every time step solves three sparse linear
systems, one for each of the `x`, `z`, and `p` directions; the two level-set
functions are treated as two right-hand sides of the same systems. Sparse LU
factorizations are reused for constant time-step sizes. The common zero set is
normally recovered by intersecting the two bilinear zero contours in each
`(z,p)` cell at every fixed `x`. If a focused zero manifold lies between
spatial grid slices, a continuous `(x,p)` contour interpolation recovers it
and the corresponding `z` zero is obtained by linear interpolation. Neither
characteristic tracing nor characteristic backtracking participates in the
numerical solve.

Run all cases from the repository root with:

```matlab
run("traditional_methods/example4_eulerian_grid/run_all_cases.m")
```

Each case produces six snapshot plots (three for `S` and three for `S_x`), two
space-time manifold plots, and two one-sided normalized manifold-error plots.
The solve time contains PDE time stepping and common-zero-set extraction;
plotting and file export are excluded. Figures and metadata are saved in
grid-specific subdirectories such as
`figures/generated/case1/grid_x32_z32_p32/` and
`results/case1/grid_x32_z32_p32/`, so different grids do not overwrite one
another. `runtime.txt` includes `maximum_normalized_manifold_error`.
