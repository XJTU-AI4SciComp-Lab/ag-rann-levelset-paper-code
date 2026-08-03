function gradient_norm = evaluate_network_gradient_norm( ...
    points, W, b, coefficients, activation_derivative, chunk_size)
%EVALUATE_NETWORK_GRADIENT_NORM Gradient norm for one or more outputs.

if nargin < 6 || isempty(chunk_size)
    chunk_size = 5000;
end
num_points = size(points, 1);
num_coordinates = size(points, 2);
num_outputs = size(coefficients, 2);
gradient_norm = zeros(num_points, num_outputs);

for first = 1:chunk_size:num_points
    last = min(first + chunk_size - 1, num_points);
    rows = first:last;
    derivative = activation_derivative(points(rows, :) * W + b);
    squared_norm = zeros(numel(rows), num_outputs);
    for coordinate = 1:num_coordinates
        component = (derivative .* W(coordinate, :)) * coefficients;
        squared_norm = squared_norm + component .^ 2;
    end
    gradient_norm(rows, :) = sqrt(squared_norm);
end
end
