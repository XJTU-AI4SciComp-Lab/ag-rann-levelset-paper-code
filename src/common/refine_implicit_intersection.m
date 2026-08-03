function points = refine_implicit_intersection( ...
    points, offsets, predictor, iterations, evaluation_chunk_size)
%REFINE_IMPLICIT_INTERSECTION Refine a multi-output zero intersection.
%
% Candidate neighborhoods are generated in center blocks so neither the
% full candidate array nor its activation matrix is held in memory.

validateattributes(points, {'numeric'}, {'2d', 'real', 'finite'});
validateattributes(offsets, {'numeric'}, {'2d', 'real', 'finite'});
validateattributes(predictor, {'function_handle'}, {'scalar'});
validateattributes(iterations, {'numeric'}, ...
    {'scalar', 'integer', 'nonnegative'});
validateattributes(evaluation_chunk_size, {'numeric'}, ...
    {'scalar', 'integer', 'positive'});
if size(points, 2) ~= size(offsets, 1)
    error("agrann:InvalidRefinementOffsets", ...
        "Point and offset dimensions must agree.");
end

candidate_count = size(offsets, 2);
center_chunk_size = max( ...
    1, floor(evaluation_chunk_size / candidate_count));

for iteration = 1:iterations
    offsets = offsets / 2;
    refined = zeros(size(points), "like", points);
    for first = 1:center_chunk_size:size(points, 1)
        last = min( ...
            first + center_chunk_size - 1, size(points, 1));
        centers = points(first:last, :);
        center_count = size(centers, 1);
        candidates = zeros( ...
            center_count, candidate_count, size(points, 2), ...
            "like", points);
        for dimension = 1:size(points, 2)
            candidates(:, :, dimension) = ...
                centers(:, dimension) + offsets(dimension, :);
        end
        candidates = reshape( ...
            candidates, center_count * candidate_count, ...
            size(points, 2));
        values = predictor(candidates);
        values = reshape( ...
            abs(values), center_count, candidate_count, []);
        [~, best] = min(sum(values .^ 2, 3), [], 2);
        selected = (best - 1) * center_count + ...
            (1:center_count)';
        refined(first:last, :) = candidates(selected, :);
    end
    points = unique(refined, "rows");
end
end
