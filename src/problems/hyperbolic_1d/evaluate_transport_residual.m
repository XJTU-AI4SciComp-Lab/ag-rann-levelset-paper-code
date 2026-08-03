function residual = evaluate_transport_residual(Pr, points, chunk_size)
%EVALUATE_TRANSPORT_RESIDUAL Evaluate the Ex1 PDE residual in chunks.

num_points = size(points, 1);
residual = zeros(num_points, 1);
for first = 1:chunk_size:num_points
    last = min(first + chunk_size - 1, num_points);
    batch = points(first:last, :);
    derivative = Pr.diff1_atv(batch * Pr.W + Pr.b);
    transport_features = ( ...
        Pr.W(1, :) + ...
        Pr.P(batch(:, 3)) .* Pr.W(2, :) - ...
        Pr.Q(batch(:, 1), batch(:, 2), batch(:, 3)) .* Pr.W(3, :)) ...
        .* derivative;
    residual(first:last) = transport_features * Pr.Ur;
end
end
