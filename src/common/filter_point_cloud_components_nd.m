function [points, diagnostics] = filter_point_cloud_components_nd( ...
    points, coordinate_scales, connection_radius, minimum_size_ratio)
%FILTER_POINT_CLOUD_COMPONENTS_ND Remove small components in N dimensions.
%
% Coordinates are normalized by COORDINATE_SCALES before a radius graph is
% constructed. Components are measured by point count, so no projection or
% surface triangulation is involved.

validateattributes(points, {'numeric'}, {'2d', 'real', 'finite'});
validateattributes(coordinate_scales, {'numeric'}, ...
    {'vector', 'real', 'finite', 'positive'});
validateattributes(connection_radius, {'numeric'}, ...
    {'scalar', 'real', 'finite', 'positive'});
validateattributes(minimum_size_ratio, {'numeric'}, ...
    {'scalar', 'real', 'finite', '>=', 0, '<=', 1});

coordinate_scales = reshape(coordinate_scales, 1, []);
if size(points, 2) ~= numel(coordinate_scales)
    error("agrann:PointCloudScaleDimensionMismatch", ...
        "Point coordinates and coordinate scales must have equal size.");
end

input_point_count = size(points, 1);
if input_point_count <= 1
    diagnostics = component_diagnostics( ...
        input_point_count, input_point_count, input_point_count, ...
        input_point_count, minimum_size_ratio, connection_radius);
    return
end

scaled_points = points ./ coordinate_scales;
neighbor_lists = rangesearch( ...
    scaled_points, scaled_points, connection_radius);
edge_targets = cell(input_point_count, 1);
for point_index = 1:input_point_count
    neighbors = neighbor_lists{point_index};
    neighbors = neighbors(neighbors > point_index);
    edge_targets{point_index} = neighbors(:);
end
edge_counts = cellfun(@numel, edge_targets);
edge_sources = repelem((1:input_point_count)', edge_counts);
edge_targets = vertcat(edge_targets{:});

if isempty(edge_sources)
    component = (1:input_point_count)';
else
    connectivity = graph( ...
        edge_sources, edge_targets, [], input_point_count);
    component = conncomp(connectivity, OutputForm="vector")';
end

component_count = max(component);
component_sizes = accumarray(component, 1, [component_count, 1]);
largest_component_size = max(component_sizes);
if largest_component_size == 1
    retain_component = true(component_count, 1);
else
    minimum_component_size = max( ...
        2, ceil(minimum_size_ratio * largest_component_size));
    retain_component = component_sizes >= minimum_component_size;
end
retained_component_count = nnz(retain_component);
points = points(retain_component(component), :);

diagnostics = component_diagnostics( ...
    input_point_count, size(points, 1), component_count, ...
    retained_component_count, minimum_size_ratio, connection_radius);
diagnostics.component_sizes = component_sizes;
end

function diagnostics = component_diagnostics( ...
    input_point_count, output_point_count, component_count, ...
    retained_component_count, minimum_size_ratio, connection_radius)
diagnostics = struct( ...
    "input_point_count", input_point_count, ...
    "output_point_count", output_point_count, ...
    "component_count", component_count, ...
    "retained_component_count", retained_component_count, ...
    "minimum_size_ratio", minimum_size_ratio, ...
    "connection_radius", connection_radius, ...
    "component_sizes", zeros(0, 1));
end
