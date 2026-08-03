function residual = evaluate_transport_residual_nd( ...
    points, W, b, coefficients, activation_derivative, ...
    operator_coefficients, chunk_size)
%EVALUATE_TRANSPORT_RESIDUAL_ND Evaluate L[Phi*c] in chunks.

num_points = size(points, 1);
num_outputs = size(coefficients, 2);
residual = zeros(num_points, num_outputs);
for first = 1:chunk_size:num_points
    last = min(first + chunk_size - 1, num_points);
    rows = first:last;
    current_points = points(rows, :);
    derivative = activation_derivative(current_points * W + b);
    velocity = operator_coefficients(current_points);
    feature_derivative = derivative .* (velocity * W);
    residual(rows, :) = feature_derivative * coefficients;
end
end
