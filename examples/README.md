# Minimal examples

Each example has an independent `run_example.m` entry point and a JSON
configuration. Run scripts from the repository root:

```matlab
run("examples/example1_hyperbolic_1d/run_example.m")
run("examples/example2_hyperbolic_2d/run_example.m")
run("examples/example3_hj_gradient_1d/run_example.m")
run("examples/example4_hj_solution_1d/run_example.m")
run("examples/example5_hj_gradient_2d/run_example.m")
```

These configurations use reduced sample and feature counts for a short
smoke run. Paper-scale settings are under `experiments/configs/`.
