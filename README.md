# AG-RaNN level-set paper code

This repository contains the implementation and numerical experiments for the paper:

**Adaptive-Growth Randomized Neural Networks for Level-Set Computation of
Multivalued Nonlinear First-Order PDEs with Hyperbolic Characteristics**

by Haoning Dang, Shi Jin, and Fei Wang.  
Status: under review.

## Method summary

The code solves level-set transport formulations of hyperbolic and
Hamilton--Jacobi equations with randomized neural networks. Hidden-layer
parameters are sampled once and fixed; output coefficients are obtained from
a linear least-squares system. Adaptive collocation concentrates points near
the zero level set, and the growth stage enriches the feature space around
large-residual points.

For every example, Gaussian sampling centers and standard deviations are
derived from the current computational region. Tube widths are calibrated
from reference-grid cells (three cells in the two-dimensional Examples 2
and 5, and six cells in Examples 1, 3, and 4). Every example selects an
independent frequency bound for each input coordinate. All five examples 
construct compressed least-squares rows on demand. 

## Installation

- MATLAB R2021b or later (tested with MATLAB R2025b)
- Statistics and Machine Learning Toolbox

Clone or download the repository, start MATLAB, and change to the repository
root. Each entry script configures the repository path for its run. Verify the
release with:

```matlab
run("tests/run_tests.m")
```

## Quick start

From the repository root, run a reduced Example 3:

```matlab
run("examples/example3_hj_gradient_1d/run_example.m")
```

All five reduced examples are listed in
[`examples/README.md`](examples/README.md). They use the same algorithms as
the paper runs but smaller sample and feature counts.

An independent Eulerian finite-difference grid baseline for all four cases of
Example 4 is available at `traditional_methods/example4_eulerian_grid/`. It
recomputes the reference solution, numerical manifold, error figures, and
timing data on every run and runs independently of the RaNN solver.

## Reproduce paper results

Each paper example has a dedicated script:

```matlab
run("experiments/reproduce_example1.m")  % 1D hyperbolic, Cases 1--4
run("experiments/reproduce_example2.m")  % 2D hyperbolic, Cases 1--2
run("experiments/reproduce_example3.m")  % 1D HJ gradient, Cases 1--4
run("experiments/reproduce_example4.m")  % 1D HJ solution + gradient
run("experiments/reproduce_example5.m")  % 2D HJ gradient
```

Paper-scale runs can require substantial memory. Exact settings are in
`experiments/configs/`. Generated files are written to:

- `figures/generated/<run>/` for figures;
- `results/<run>/config_used.json` for the effective configuration;
- `results/<run>/runtime.txt` for plot-free least-squares stage times, total
  solve time, and the final-stage `maximum_normalized_manifold_error`;
- `results/<run>/frequency_bounds.json` for the searched frequency bounds
  \(r_1\), \(r_2\), and the bound used by the current layer.
- `results/<run>/sketching.json` for the requested and actual compressed
  row counts and each stage's compression diagnostics.

## Configuration

Cases and stages are selected in JSON instead of by commenting source lines.
The main switches are:

- `case_id`: numerical case;
- `seed`: fixed random seed (`1` in all paper configs);
- `parameters`: collocation counts, feature counts, penalty,
  plotting-grid size, and growth sizes;
- `stages.adaptive`: enable adaptive collocation;
- `stages.growth` and `stages.growth_layers`: enable two or three Example 1
  feature layers;
- `growth.layer_count`: select two or three directly computed Example 2
  feature layers;
- `sketching.*`: for all examples, control the compressed row count and
  the number of source rows averaged into each sketch row;
- `output.*`: figure visibility, figure saving, metadata saving, and paths.

## Repository layout

```text
.
├── src/common/                 shared RaNN and configuration utilities
├── src/problems/               problem-specific PDE, sampling, and plotting code
├── examples/                   reduced independently runnable examples
├── experiments/                paper-scale reproduction scripts and configs
├── traditional_methods/        independent Example 4 Eulerian baseline
├── data/                       data requirements and generation notes
├── figures/paper/              retained paper EPS outputs
├── results/                    generated run metadata (large results ignored)
├── tests/                      unit, smoke, and output-determinism tests
└── docs/                       method, reproduction, and implementation notes
```

## Tests

```matlab
run("tests/run_tests.m")
```

The regression tests check repeated-run graphics determinism for the
fixed-seed Example 1 and Example 3 runs.
The quick smoke suite executes all five solver families.

## Paper information

- **Title:** Adaptive-Growth Randomized Neural Networks for Level-Set
  Computation of Multivalued Nonlinear First-Order PDEs with Hyperbolic
  Characteristics
- **Authors:** Haoning Dang, Shi Jin, Fei Wang
- **Journal / preprint:** under review
- **DOI / arXiv:** arXiv:2603.01093
- **Corresponding author:** Fei Wang (`feiwang.xjtu@xjtu.edu.cn`)
- **Code maintainer:** Haoning Dang (`haoningdang.xjtu@stu.xjtu.edu.cn`)

## Citation

```bibtex
@unpublished{dang2026agrann_levelset,
  title  = {Adaptive-Growth Randomized Neural Networks for Level-Set
            Computation of Multivalued Nonlinear First-Order PDEs with
            Hyperbolic Characteristics},
  author = {Dang, Haoning and Jin, Shi and Wang, Fei},
  year   = {2026}
}
```

## License

BSD 3-Clause. See [`LICENSE`](LICENSE).
