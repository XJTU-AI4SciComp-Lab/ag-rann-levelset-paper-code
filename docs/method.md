# Method notes

The nonlinear first-order PDE is represented through a linear transport
equation for a level-set function in augmented phase space. A randomized
neural network approximation has the form

\[
\phi_\rho(X) = \sum_{j=1}^{m} u_j \rho(W_j \cdot X + b_j),
\]

where hidden parameters \(W_j,b_j\) are sampled and fixed. The coefficients
\(u_j\) are obtained by a boundary-penalized linear least-squares solve.

The numerical procedure has three stages.

1. Fit a coarse RaNN using normally distributed phase-space samples.
2. Select collocation points in a tube around the approximate zero level
   set and refit the same feature basis.
3. Where enabled, add localized features at large-residual points.

All paper experiments use the Gaussian activation
\(\rho(x)=\exp(-x^2/2)\). Its derivatives are implemented analytically in
`src/common/activation.m`.

The sampling distribution is determined from the center and half-width of
the current computational region. Adaptive tubes use the approximate normal
distance \(|V|/\|\nabla V\|\), with tolerances corresponding to six cells
in Examples 1 and 3 and three cells in Examples 2, 4 and 5. The finer
grid in Table 7 uses six cells.

Every example searches independent RaNN frequency bounds in all of its
augmented phase-space coordinates. The search combines target spectra,
cached bound evaluations, doubling, and a Pareto-knee choice. Nonsmooth
initial targets are smoothed only for frequency selection. The PDE solve
uses the original target.

All five examples apply a sparse signed row sketch before each
least-squares solve. Each sketch row combines distinct source rows with
independent signs and weights of magnitude \(1/\sqrt{n_S}\). Right-hand
sides sharing a matrix use the same sketch. The solver assembles the
reduced matrix directly in blocks, including growth-feature derivatives
in Examples 1 and 2. The finer-grid experiment in Example 5 uses rejection
sampling to draw sketch indices from the tube.

Every solver family produces one-sided normalized manifold-error figures
after the normal and adaptive stages. Enabled growth stages produce an
additional error figure. Multi-output examples show one projection for each
solution or gradient component while measuring distance in the complete
augmented phase space.
