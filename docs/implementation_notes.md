# Implementation notes

## From input to output

`agrann_run` loads the chosen problem through `src/common/run_problem.m`.
The runner isolates the problem-specific MATLAB path, applies the output
settings and restores the caller's environment on exit. Each solver
keeps its fitted state in the returned `state` field. Output files are
written only when enabled in the configuration.

`build_sketched_least_squares` requests blocks of original rows through
a callback. It combines signed contributions directly into the reduced
matrix. Example 5 can provide accepted sketch indices and signs from
`rejection_sketch`. The remaining fits draw distinct indices within
each sketch row using MATLAB's random stream.

## Dense zero-set extraction

`sample_refined_zero_set` reuses grid values across scalar sweep directions.
`joint_level_points` handles the two-field searches. It keeps the physical
support radius tied to the original grid when the extraction grid changes.

The large four-dimensional grids use `screen_lattice` to interpolate
Gaussian sums at grid vertices in slabs. The screen uses a Chebyshev
remainder estimate and a floating-point guard. It evaluates uncertain
vertices, additional probes and the corners of retained rectangles directly.
The network supplies all subdivision values and the final residual check.

`gaussian_pair.cu` evaluates both Gaussian sums in double precision. The
included text PTX targets compute capability 8.0 and was built with CUDA
12.2. To rebuild it in `src/common` using the CUDA toolkit, run

~~~sh
nvcc -ptx -arch=compute_80 gaussian_pair.cu -o gaussian_pair.ptx
~~~

The wrapper probes the GPU result against a CPU evaluation and can fall
back to CPU blocks. The small examples use direct evaluation.

## Checks

`tests/run_tests.m` exercises reduced solves, repeatability, sketch assembly,
root refinement and the terminal-time convention. The separate
`experiments/verify_paper_results.m` checks files from full-size runs.
None of the solvers imports the numerical targets used by the verifier.
