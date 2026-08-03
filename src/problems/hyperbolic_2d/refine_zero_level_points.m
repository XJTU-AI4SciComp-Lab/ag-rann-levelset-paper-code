function points = refine_zero_level_points( ...
    points, offsets, iteration_count, predictor, evaluation_chunk_size)
%REFINE_ZERO_LEVEL_POINTS Refine 81-point neighborhoods in row chunks.

validateattributes(iteration_count, {'numeric'}, ...
    {'scalar', 'integer', 'nonnegative'});
validateattributes(predictor, {'function_handle'}, {'scalar'});
evaluation_chunk_size = max(1, floor(evaluation_chunk_size));
candidate_count = size(offsets, 2);
center_chunk_size = max( ...
    1, floor(evaluation_chunk_size / candidate_count));

for iteration = 1:iteration_count
    if isempty(points)
        return
    end
    point_count = size(points, 1);
    offsets = offsets / 2;
    selected_points = zeros(size(points), "like", points);

    for first = 1:center_chunk_size:point_count
        last = min(first + center_chunk_size - 1, point_count);
        rows = first:last;
        block_count = numel(rows);
        centers = reshape(points(rows, :), block_count, 1, 4);
        candidate_points = zeros( ...
            block_count, candidate_count, 4, "like", points);
        for coordinate = 1:4
            candidate_points(:, :, coordinate) = ...
                offsets(coordinate, :) + centers(:, :, coordinate);
        end
        candidate_points = reshape( ...
            candidate_points, block_count * candidate_count, 4);
        candidate_values = abs(reshape( ...
            evaluate_function_in_chunks( ...
                predictor, candidate_points, evaluation_chunk_size), ...
            block_count, candidate_count));
        [~, selected_candidate] = min( ...
            candidate_values .^ 2, [], 2);
        selected_linear_index = ...
            (selected_candidate - 1) * block_count + ...
            (1:block_count)';
        selected_points(rows, :) = ...
            candidate_points(selected_linear_index, :);
    end
    points = unique(selected_points, "rows");
end
end
