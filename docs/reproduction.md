# Reproducing the numerical results

Start MATLAB in the repository root. Run the scripts individually or use
`run("experiments/run_all.m")`. Each script reads its own JSON configuration
and saves outputs in a case-specific subdirectory. The full sequence runs
serially. On machines with limited RAM, close other large MATLAB jobs
before running the 100,000-row sketches in Example 2.

## Environment

- The validation environment uses MATLAB R2025b Update 5 and Statistics and Machine Learning Toolbox.
- Examples 4 and 5 can use a CUDA GPU through Parallel Computing Toolbox.
  The reference environment has 32 GB of RAM and a 16 GB NVIDIA GPU.
  The CPU fallback for the four-dimensional searches can be much slower.
- Table 7 uses NumPy's PCG64 through MATLAB's Python interface. A tested
  combination is Python 3.12 with NumPy 2.3.5. Select a Python environment
  containing NumPy before MATLAB loads Python. For example, run
  `pyenv(Version="/path/to/python")` or set the `AGRANN_PYTHON` environment
  variable to the Python executable. Check it with `disp(py.numpy.version.version)`.
- All examples initialize MATLAB's random stream with seed 1. The additional
  proposal stream for Table 7 uses the seed vector [31415, 51, component].
  Script settings limit the numerical threads for repeatability and restore
  the prior setting on return. Example 3 fits with eight threads and
  evaluates the dense zero sets with two. The order of floating-point
  summation can affect sign tests near a root.

## Sampling and error measurement

The training grid determines the collocation tube. Increasing the extraction
density only changes sampling of the fitted zero level set. Each scalar
sweep brackets zero on grid edges and bisects sign changes 23 times. For
a pair of fields, two coordinate-plane sweeps subdivide rectangles where
both fields bracket zero and check the final residuals on the network.

| Example | Numerical extraction grid | Error evaluation |
|---|---|---|
| 1 | 51 × 101 × 801 | Space–time, both spatial and level directions |
| 2 | 97 × 97 × 241 per snapshot | Final time, two spatial and one level direction |
| 3 | 51 × 201 × 401 | Space–time, characteristic reference points |
| 4 | 233⁴ before restricting cells to the comparison region | Space–time, both solution and gradient |
| 5 | 157⁴ per snapshot | Final time, both gradient components |

For each reference point, divide each coordinate by the corresponding
comparison-domain length and take its Euclidean distance to the nearest
normalized numerical point. The reported error is the maximum of these
distances. For Examples 2 and 5 the initial snapshot is included for
visualization. Only the final snapshot enters the numerical comparison.

Example 4 and the Eulerian solver use the same uniform 51 × 51 grid in
time and initial position, the same domain restriction and the same
coordinate scales. The retained reference counts are 937, 1683, 2459 and
1970. Table 5 records the actual implicit step counts at each resolution.

## Example 5

The two configurations can also be run separately.

~~~matlab
agrann_run("hj_gradient_2d", "experiments/configs/paper_example5.json");
agrann_run("hj_gradient_2d", "experiments/configs/paper_example5_grid51.json");
~~~

Table 6 uses 20 nodes per coordinate and a three-cell tube. The code
estimates the two condition numbers from the singular values of the thin
QR factors. Column-scaled QR, truncated SVD and Tikhonov use the same
matrices and right-hand sides as QR. The last two methods use a cutoff
or regularization parameter of 1e-8 times the largest singular value.

Table 7 regenerates the same initial network, then switches to 51 nodes
per coordinate and a six-cell tube. Each proposal identifies an interior
or initial-condition row by its linear index. Accepted indices fill
40,000 rows of 16 distinct entries per component. The count of tested
candidates includes the last proposal block of 32,768 draws for each
component. The adaptive solve and the extraction support check both work
without allocating the complete five-dimensional grid.

## Verify a run

~~~matlab
addpath("experiments")
verify_paper_results()       % all tables
verify_paper_results([6 7])  % both Example 5 runs
~~~

The verifier compares the results printed to five significant digits,
checks the intermediate errors quoted in the text, and tests counts,
frequencies, sketch dimensions, condition numbers and the solver comparison.
It also checks for the expected case figures. Missing runs or mismatches
raise an error. Floating-point libraries, thread counts and hardware can
affect the last digits, especially in rank-deficient least-squares systems.
MATLAB rank warnings are left visible. Reproduce with the recorded
configuration before comparing runs from different environments.
