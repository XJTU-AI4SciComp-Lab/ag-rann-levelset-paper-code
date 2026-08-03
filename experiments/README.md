# Paper-scale reproduction

Run an individual experiment from the repository root:

```matlab
run("experiments/reproduce_example1.m")
```

`run_all.m` executes all cases and can require substantial memory and time.
The exact paper-scale settings live in `experiments/configs/`. Generated
figures go to `figures/generated/`; effective configs and runtimes go to
`results/`.
