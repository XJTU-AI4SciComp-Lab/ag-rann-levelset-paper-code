# AG-RaNN level-set experiments

MATLAB implementation of **Adaptive-Growth Randomized Neural Networks for
Level-Set Computation of Multivalued Solutions to Nonlinear First-Order PDEs
with Hyperbolic Characteristics** by Haoning Dang, Shi Jin and Fei Wang.

The examples approximate multivalued solutions by fitting level-set functions
in an augmented space. The solver draws Gaussian features, fits their output
coefficients by sketched least squares, and refits near the zero level set.
Examples 1 and 2 also add localized features. The numerical zero sets are
extracted independently of the reference points used for error measurement.

## Get started

Use MATLAB with Statistics and Machine Learning Toolbox. The paper runs
were checked with MATLAB R2025b. Start in the repository root.

~~~matlab
run("examples/example3_hj_gradient_1d/run_example.m")
run("tests/run_tests.m")
~~~

The [small examples](examples/README.md) exercise all five solvers.
The full runs use much larger grids and can take substantial time and
memory. A CUDA GPU and Parallel Computing Toolbox accelerate Examples 4
and 5. Table 7 also uses NumPy for the proposal and sign streams. See the
[setup and reproducibility notes](docs/reproduction.md) before a full run.

## Reproduce the paper

Run all seven tables, the numerical figures and the two method illustrations
with one command. The last step checks the results at the precision displayed
in the paper. Timings are recorded separately and excluded from the checks.

~~~matlab
run("experiments/run_all.m")
~~~

Each entry point below also works independently.

| Table | Experiment | MATLAB command |
|---|---|---|
| 1 | Scalar hyperbolic equation in 1D, Cases 1–4 | `run("experiments/reproduce_example1.m")` |
| 2 | Scalar hyperbolic equation in 2D, Cases 1–2 | `run("experiments/reproduce_example2.m")` |
| 3 | Hamilton–Jacobi gradient in 1D, Cases 1–4 | `run("experiments/reproduce_example3.m")` |
| 4 | Hamilton–Jacobi solution and gradient in 1D | `run("experiments/reproduce_example4.m")` |
| 5 | Eulerian baseline, four cases on three grids | `run("traditional_methods/example4_eulerian_grid/run_all_cases.m")` |
| 6–7 | Hamilton–Jacobi gradient in 2D, both reference grids | `run("experiments/reproduce_example5.m")` |

To check a subset after running it, pass the table numbers to the verifier.

~~~matlab
addpath("experiments")
verify_paper_results([4 5])
~~~

The scripts write EPS figures to `figures/generated/` and per-stage errors,
configuration, sketch dimensions and frequency bounds to [results/](results/README.md).
The [Eulerian baseline](traditional_methods/example4_eulerian_grid/README.md)
writes its own table in `traditional_methods/example4_eulerian_grid/results/table5.csv`.
Solvers generate their inputs from the case definitions and seeds. They do
not load reference answers or precomputed models.

## Code map

- [Paper configurations](experiments/configs/) control stages, sampling, sketch sizes and output.
- [Problem definitions](src/problems/) implement the PDEs, collocation, fitting and plots.
- [Shared routines](src/common/) assemble sketch rows, extract zero sets and write diagnostics.
- [Method notes](docs/method.md) describe the numerical approach.
- [Implementation notes](docs/implementation_notes.md) explain memory use and accelerated evaluation.

## Paper information

- **Title** Adaptive-Growth Randomized Neural Networks for Level-Set
  Computation of Multivalued Solutions to Nonlinear First-Order PDEs with Hyperbolic
  Characteristics
- **Authors** Haoning Dang, Shi Jin, Fei Wang
- **Status** Under review
- **Preprint** [arXiv:2603.01093](https://arxiv.org/abs/2603.01093)
- **Corresponding author** Fei Wang (`feiwang.xjtu@xjtu.edu.cn`)
- **Code maintainer** Haoning Dang (`haoningdang.xjtu@stu.xjtu.edu.cn`)

## Citation

```bibtex
@unpublished{dang2026agrann_levelset,
  title  = {Adaptive-Growth Randomized Neural Networks for Level-Set
            Computation of Multivalued Solutions to Nonlinear First-Order PDEs with
            Hyperbolic Characteristics},
  author = {Dang, Haoning and Jin, Shi and Wang, Fei},
  year   = {2026}
}
```

## License

BSD 3-Clause. See [`LICENSE`](LICENSE).
