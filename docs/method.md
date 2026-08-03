# Method notes

The nonlinear first-order PDE is represented through a linear transport
equation for a level-set function in augmented phase space. A randomized
neural network approximation has the form

\[
\phi_\rho(X) = \sum_{j=1}^{m} u_j \rho(W_j \cdot X + b_j),
\]

where hidden parameters \(W_j,b_j\) are sampled and fixed. The coefficients
\(u_j\) are obtained by a boundary-penalized linear least-squares solve.

The workflow has three numerical stages:

1. fit a coarse RaNN using normally distributed phase-space samples;
2. retain collocation points in a tube around the approximate zero level set
   and refit the same feature basis;
3. where enabled, add localized growth features around large-residual points.

All paper experiments use the Gaussian activation
\(\rho(x)=\exp(-x^2/2)\). Its derivatives are implemented analytically in
`src/common/activation.m`.

The sampling distribution is determined from the center and half-width of
the current computational region. Adaptive tubes use the approximate normal
distance \(|V|/\|\nabla V\|\), with tolerances corresponding to three cells
in the two-dimensional Examples 2 and 5, and six cells in the other
examples.

Every example searches independent RaNN frequency bounds in all of its
augmented phase-space coordinates. The search combines target spectra,
cached bound evaluations, doubling, and a Pareto-knee choice. Nonsmooth
initial targets are smoothed only for frequency selection; the PDE solve
uses the original target.

All five examples apply a sparse signed row sketch before each
least-squares solve. The configurable sketch combines independently sampled
source rows using coefficients \(+1/\sqrt{n_S}\) or
\(-1/\sqrt{n_S}\). Multi-output systems share the same sketch for all right-hand
sides. Sketch rows, including the growth-feature derivatives in Examples 1
and 2, are evaluated on demand instead of first constructing the complete
least-squares matrix. Network evaluations and zero-level refinement
neighborhoods are likewise processed in bounded-memory chunks where
applicable.

Every solver family produces one-sided normalized manifold-error figures
after the normal and adaptive stages. Enabled growth stages produce an
additional error figure. Multi-output examples show one projection for each
solution or gradient component while measuring distance in the complete
augmented phase space.
