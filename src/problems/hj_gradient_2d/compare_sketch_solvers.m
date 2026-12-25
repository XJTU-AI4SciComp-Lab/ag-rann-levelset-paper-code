function [kappa, coefficients] = compare_sketch_solvers(A, rhs, relative_cutoff)
%COMPARE_SKETCH_SOLVERS Use the identical sketched matrix for all fits.
% Singular values of the thin R factor equal those of A. There is no
% formation of A'*A, which would square the condition number.
column_norms = vecnorm(A);
coefficients.scaled_QR = solve_least_squares(A ./ column_norms, rhs) ...
    ./ column_norms';
[Q, R] = qr(A, 0);
y = Q' * rhs;
clear Q
[U, S, V] = svd(R, 'econ');
sigma = diag(S);
kappa = sigma(1) / sigma(end);
cutoff = relative_cutoff * sigma(1);
projection = U' * y;
keep = sigma > cutoff;
coefficients.TSVD = V(:, keep) * (projection(keep) ./ sigma(keep));
coefficients.Tikhonov = V * ((sigma ./ (sigma.^2 + cutoff^2)) .* projection);
end
