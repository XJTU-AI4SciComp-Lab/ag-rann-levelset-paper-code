# Implementation notes

## Configuration

Case selection and numerical parameters are defined in JSON configurations.
Numerical sizes remain configurable, while sampling
statistics, adaptive-tube tolerances, and RaNN frequency bounds are derived
automatically from each problem and computational region. All five examples
use independently searched bounds for each input coordinate.

The public configuration switches control:

- paper case and final time;
- adaptive sampling and implemented growth stages;
- the number of directly computed Example 2 growth layers;
- display of growth results;
- figure visibility and saving.

## Memory control

`evaluate_network.m` processes independent query rows in configurable chunks
to bound memory use during high-dimensional post-processing. Chunking does
not change the network expression or the order of random numbers; different
BLAS blocking can change the last floating-point bit (the tested bound is
\(10^{-14}\)).

## Regression evidence

`tests/reference/` stores graphics-data signatures for the deterministic
default runs of Examples 1 and 3. The regression tests require
exact equality. Reduced smoke configurations cover all five solver families,
and all paper cases have been exercised with the reduced settings.
