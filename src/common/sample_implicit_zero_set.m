function points = sample_implicit_zero_set( ...
    predictor, coordinate_axes, chunk_size)
%SAMPLE_IMPLICIT_ZERO_SET Locate all sign-changing roots on the last axis.
%
% COORDINATE_AXES is a cell array such as {t,x,p} or {t,x1,x2,p}.

num_dimensions = numel(coordinate_axes);
if num_dimensions < 2
    error("agrann:InsufficientDimensions", ...
        "At least two coordinate axes are required.");
end
for dimension = 1:num_dimensions
    validateattributes(coordinate_axes{dimension}, {'numeric'}, ...
        {'vector', 'real', 'finite', 'nonempty'});
end
if numel(coordinate_axes{end}) < 2
    error("agrann:InsufficientLevelSamples", ...
        "The last coordinate needs at least two samples.");
end

grids = cell(1, num_dimensions);
[grids{:}] = ndgrid(coordinate_axes{:});
query = zeros(numel(grids{1}), num_dimensions);
for dimension = 1:num_dimensions
    query(:, dimension) = grids{dimension}(:);
end

values = evaluate_function_in_chunks(predictor, query, chunk_size);
if size(values, 2) ~= 1
    error("agrann:NonScalarLevelSet", ...
        "Zero-set sampling requires a scalar implicit function.");
end
values = reshape(values, size(grids{1}));

lower_index = repmat({':'}, 1, num_dimensions);
upper_index = lower_index;
lower_index{end} = 1:numel(coordinate_axes{end}) - 1;
upper_index{end} = 2:numel(coordinate_axes{end});
lower_values = values(lower_index{:});
upper_values = values(upper_index{:});

crossings = ...
    lower_values == 0 | ...
    upper_values == 0 | ...
    (lower_values < 0 & upper_values > 0) | ...
    (lower_values > 0 & upper_values < 0);
linear_indices = find(crossings);
if isempty(linear_indices)
    points = zeros(0, num_dimensions);
    return
end

subscripts = cell(1, num_dimensions);
[subscripts{:}] = ind2sub(size(crossings), linear_indices);
points = zeros(numel(linear_indices), num_dimensions);
for dimension = 1:num_dimensions - 1
    points(:, dimension) = reshape( ...
        coordinate_axes{dimension}(subscripts{dimension}), [], 1);
end

level_axis = coordinate_axes{end};
lower_level = reshape(level_axis(subscripts{end}), [], 1);
upper_level = reshape(level_axis(subscripts{end} + 1), [], 1);
lower_at_crossing = lower_values(linear_indices);
upper_at_crossing = upper_values(linear_indices);
denominator = upper_at_crossing - lower_at_crossing;
fraction = zeros(size(denominator));
nonzero = denominator ~= 0;
fraction(nonzero) = -lower_at_crossing(nonzero) ./ denominator(nonzero);
points(:, end) = lower_level + fraction .* (upper_level - lower_level);
points = unique(points, "rows", "stable");
end
