# Eulerian grid baseline for Example 4

From the repository root, reproduce all twelve entries of Table 5 in MATLAB.

```matlab
run("traditional_methods/example4_eulerian_grid/run_all_cases.m")
```

The script runs the four cases at each of the three resolutions `n = 32, 64, 128`.
It writes `results/table5.csv` in this directory, with one row for each case and
resolution. Each row gives the grid size in each spatial coordinate, the actual
number of implicit time steps, the number of exact reference points, the
maximum normalized manifold error, and the solve time in seconds. Per-run
metadata are in `results/caseK/grid_xN_zN_pN/`. The largest grid has 2,097,152
unknowns per field and can take several minutes per case.

To generate plots for the single case and grid in `config.json`, run

```matlab
run("traditional_methods/example4_eulerian_grid/run_example.m")
```

The default is Case 1 with `n = 64`. The ten plots include snapshots of
the two components at three times, two space-time projections, and two
projections of the pointwise error. They are written under `figures/generated/`.

## Discretization

The level-set fields satisfy the same linear transport equation

```text
phi_t + p phi_x + (p^2/2 - V(x)) phi_z - V_x(x) phi_p = 0.
```

A backward-Euler upwind step advances both fields on a fixed tensor grid
in `(x,z,p)`. Directional splitting gives three sparse systems with two
right-hand sides per time step. The solver reuses the LU factors for
constant steps. It uses a CFL coefficient of 0.75, fitting the time steps
to `n` uniformly spaced output times and a separate midpoint snapshot.
The solve timer includes setup, factorization and stepping. Reconstruction,
error evaluation, plotting and file output are outside the timer.

## Reconstruction and comparison

The gradient field is independent of `z`. At each output time,
`refined_eulerian_zero_set.m` bisects its zeroes in `p` at fixed `x` and
in `x` at fixed `p`. Each family has `4*n - 3` sections, covering grid
knots and quarter intervals. The solution field is then bisected along
`z` at the recovered positions. All interpolated values come from the PDE
grid. The code checks the residuals of both fields at every recovered point.

`example4_error_reference.m` constructs the same characteristic samples as
the AG-RaNN comparison in Table 4. A 51 by 51 grid in `(t,x0)` uses the
interval `[-1.5,1.5]` for Cases 1–3 and `[-2.5,2.5]` for Case 4. Clipping
to the comparison domain leaves 937, 1,683, 2,459 and 1,970 reference
points, respectively. Each coordinate in `(t,x,S,p)` is divided by its
comparison interval length. The reported error is the largest distance
from a normalized exact sample to its nearest normalized numerical point.
The exact curves for the snapshot figures have a separate plotting grid.
