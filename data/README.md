# Data

The repository is self-contained. MATLAB scripts generate all collocation
points, reference manifolds, and initial or boundary data analytically from
the checked-in JSON configurations.

The two small MAT files under `tests/reference/` are deterministic regression
fixtures, not experimental input data. Generated numerical results belong in
`results/`, and generated figures belong in `figures/generated/`; both are
ignored by Git.
