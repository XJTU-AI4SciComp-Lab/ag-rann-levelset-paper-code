function keep = tube_membership(grid, ids, coarse)
%TUBE_MEMBERSHIP Test both level-set tubes at the requested grid rows.
% The gradient includes time even on the initial-condition block.
W = coarse.W;
b = coarse.b;
C = coarse.Ur;
dC = [W' .* C(:, 1), W' .* C(:, 2)];
block = coarse.evaluation_chunk_size;
use_gpu = size(W, 2) >= 1000 && exist('canUseGPU', 'file') && canUseGPU;
if use_gpu
    W = gpuArray(W);
    b = gpuArray(b);
    C = gpuArray(C);
    dC = gpuArray(dC);
    block = max(block, 4096);
end
keep = false(numel(ids), 2);
for first = 1:block:numel(ids)
    rows = first:min(first + block - 1, numel(ids));
    [X, interior] = grid_rows(grid, ids(rows));
    tolerance = repmat(coarse.epsilon_A_boundary, numel(rows), 1);
    tolerance(interior) = coarse.epsilon_A_interior;
    if use_gpu
        X = gpuArray(X);
    end
    z = X * W + b;
    h = exp(-0.5 * z.^2);
    field = h * C;
    gradient = (-z .* h) * dC;
    norms = [vecnorm(gradient(:, 1:5), 2, 2), ...
             vecnorm(gradient(:, 6:10), 2, 2)];
    distance = abs(field) ./ max(norms, eps);
    if use_gpu
        distance = gather(distance);
    end
    keep(rows, :) = distance < tolerance;
end
end
