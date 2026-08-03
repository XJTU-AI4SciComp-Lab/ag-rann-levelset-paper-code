function values = evaluate_network(points, W, b, coefficients, activation_function, chunk_size)
%EVALUATE_NETWORK Evaluate a RaNN in bounded-memory row chunks.
%
% Chunking changes peak memory only. Each row uses the same expression as
% activation_function(points * W + b) * coefficients.

if nargin < 6 || isempty(chunk_size) || ~isfinite(chunk_size)
    chunk_size = size(points, 1);
end

chunk_size = max(1, floor(chunk_size));
values = zeros(size(points, 1), size(coefficients, 2), "like", points);

for first = 1:chunk_size:size(points, 1)
    last = min(first + chunk_size - 1, size(points, 1));
    rows = first:last;
    values(rows, :) = activation_function(points(rows, :) * W + b) * coefficients;
end
end
