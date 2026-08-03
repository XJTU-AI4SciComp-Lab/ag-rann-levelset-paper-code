function diagnostics = plot_filtered_zero_contour( ...
    x_grid, level_grid, values, reference_x, reference_level, line_width)
%PLOT_FILTERED_ZERO_CONTOUR Draw Ex1 without detached spurious components.
%
% Filtering is applied only to independent 2D contour components. A
% component is retained when its median distance to the analytical polyline
% is at most three plotting-grid cells. Distance is measured to every line
% segment, not only to sampled reference points; this is essential for the
% jump connector in Case 2. At least the closest component is always
% retained. The numerical values used by training, adaptive sampling,
% three-dimensional plots, and error analysis are not modified.

if nargin < 6
    line_width = 1.5;
end

x_axis = x_grid(1, :);
level_axis = level_grid(:, 1).';
contour_matrix = contourc(x_axis, level_axis, values, [0, 0]);
components = parse_contour_components(contour_matrix);
component_count = numel(components);
if component_count == 0
    diagnostics = empty_diagnostics;
    return
end

reference = [reference_x(:), reference_level(:)];
reference = reference(all(isfinite(reference), 2), :);
x_spacing = representative_spacing(x_axis);
level_spacing = representative_spacing(level_axis);
scale = [x_spacing, level_spacing];

median_distances = inf(component_count, 1);
if ~isempty(reference)
    normalized_reference = reference ./ scale;
    for index = 1:component_count
        normalized_component = components{index} ./ scale;
        distance = distance_to_polyline( ...
            normalized_component, normalized_reference);
        median_distances(index) = median(distance);
    end
end

maximum_distance_cells = 3;
retained = median_distances <= maximum_distance_cells;
if ~any(retained)
    [~, closest] = min(median_distances);
    retained(closest) = true;
end

% This is the single-level color produced by the existing Ex1 contour plots.
numerical_color = [18, 191, 184] ./ 255;
for index = find(retained).'
    component = components{index};
    plot(component(:, 1), component(:, 2), ...
        Color=numerical_color, LineWidth=line_width)
end

diagnostics = struct( ...
    "component_count", component_count, ...
    "retained_component_count", nnz(retained), ...
    "removed_component_count", nnz(~retained), ...
    "maximum_reference_distance_grid_cells", maximum_distance_cells, ...
    "median_reference_distances_grid_cells", median_distances);
end

function distance = distance_to_polyline(points, polyline)
if size(polyline, 1) < 2
    [~, distance] = knnsearch(polyline, points);
    return
end

segment_start = polyline(1:end - 1, :);
segment_vector = polyline(2:end, :) - segment_start;
segment_length_squared = sum(segment_vector .^ 2, 2);
distance = inf(size(points, 1), 1);
for point_index = 1:size(points, 1)
    offset = points(point_index, :) - segment_start;
    fraction = sum(offset .* segment_vector, 2) ./ ...
        max(segment_length_squared, eps);
    fraction = min(1, max(0, fraction));
    projection = segment_start + fraction .* segment_vector;
    distance(point_index) = min(vecnorm( ...
        points(point_index, :) - projection, 2, 2));
end
end

function components = parse_contour_components(contour_matrix)
components = cell(0, 1);
cursor = 1;
while cursor < size(contour_matrix, 2)
    point_count = contour_matrix(2, cursor);
    if point_count <= 0 || cursor + point_count > size(contour_matrix, 2)
        break
    end
    component = contour_matrix(:, cursor + (1:point_count)).';
    if size(component, 1) >= 2
        components{end + 1, 1} = component; %#ok<AGROW>
    end
    cursor = cursor + point_count + 1;
end
end

function spacing = representative_spacing(axis_values)
differences = abs(diff(unique(axis_values(:))));
differences = differences(differences > 0 & isfinite(differences));
if isempty(differences)
    spacing = 1;
else
    spacing = median(differences);
end
end

function diagnostics = empty_diagnostics
diagnostics = struct( ...
    "component_count", 0, ...
    "retained_component_count", 0, ...
    "removed_component_count", 0, ...
    "maximum_reference_distance_grid_cells", 3, ...
    "median_reference_distances_grid_cells", zeros(0, 1));
end
