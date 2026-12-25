function error_plot = analyze_spacetime_error( ...
    Pr, predictor, error_config, stage)
%ANALYZE_SPACETIME_ERROR Plot the full space-time zero-set error.
%
% Allow independent p resolutions for the analytic and numerical fields.
% Both numerical sweeps share the same refined grid on each time slice.
times = linspace(0, Pr.T, error_config.time_samples);
spatial_axis = linspace( ...
    Pr.D(1), Pr.D(2), error_config.spatial_samples);
level_axis = linspace( ...
    Pr.D(3), Pr.D(4), error_config.level_samples);
coordinate_axes = {times, spatial_axis, level_axis};

exact_predictor = @(points) exact_level_set(points, Pr);
exact_points = sample_implicit_zero_set( ...
    exact_predictor, coordinate_axes, ...
    error_config.evaluation_chunk_size);
numerical_axes = coordinate_axes;
if isfield(error_config, 'numerical_level_samples')
    n = error_config.numerical_level_samples;
    validateattributes(n, {'numeric'}, {'scalar','integer','finite','>=',3});
    if mod(n,2) ~= 1
        error('agrann:InvalidNumericalLevelSamples', ...
            'numerical_level_samples must be odd for midpoint refinement.');
    end
    % sample_refined_zero_set inserts one midpoint per grid interval.
    numerical_axes{3} = linspace(Pr.D(3), Pr.D(4), (n+1)/2);
end
numerical_points = sample_refined_zero_set( ...
    predictor, numerical_axes, ...
    error_config.evaluation_chunk_size, [3 2], 23);
[exact_points, numerical_points] = restrict_to_feature_support( ...
    exact_points, numerical_points, Pr);
if isempty(exact_points) || isempty(numerical_points)
    error("agrann:EmptyErrorManifold", ...
        "Exact or numerical zero-set sampling returned no points.");
end

coordinate_scale = [ ...
    max(Pr.T, eps), ...
    Pr.D(2) - Pr.D(1), ...
    Pr.D(4) - Pr.D(3)];
exact_normalized = exact_points ./ coordinate_scale;
numerical_normalized = numerical_points ./ coordinate_scale;
[~, pointwise_error] = knnsearch( ...
    numerical_normalized, exact_normalized);

error_plot = struct( ...
    "stage", string(stage), ...
    "reference_count", size(exact_points, 1), ...
    "maximum_errors", max(pointwise_error));
figure(Tag="error_analysis")
scatter3( ...
    exact_points(:, 2), exact_points(:, 3), exact_points(:, 1), ...
    8, pointwise_error, "filled");
axis(Pr.D)
view(-38, 30)
grid on
xlabel("$x$", Interpreter="latex")
ylabel("$u$", Interpreter="latex")
zlabel("$t$", Interpreter="latex")
color_bar = colorbar;
color_bar.Label.String = ...
    "normalized distance to numerical zero level set";
end

function [exact_points, numerical_points] = restrict_to_feature_support( ...
    exact_points, numerical_points, Pr)
% Match the physical and learned-feature support used by level-set plots.
if Pr.i == 3
    exact_points = exact_points( ...
        exact_points(:, 2) >= exact_points(:, 1) - 1, :);
    numerical_points = numerical_points( ...
        numerical_points(:, 2) >= numerical_points(:, 1) - 1, :);
end
end

function values = exact_level_set(points, Pr)
time = points(:, 1);
x = points(:, 2);
p = points(:, 3);

if Pr.i == 4
    initial_x = cos(time) .* x - sin(time) .* p;
    initial_p = sin(time) .* x + cos(time) .* p;
    values = initial_p - Pr.u0(initial_x);
elseif Pr.i == 2 || Pr.i == 3
    initial_x = x - p .* time;
    values = discontinuous_initial_level_set(initial_x, p, Pr.i);
else
    initial_x = x - p .* time;
    values = p - Pr.u0(initial_x);
end
end

function values = discontinuous_initial_level_set(x, p, case_id)
% The zero set is the closed graph of u0, including its vertical jump.
if case_id == 2
    left_value = -1;
    right_value = 1;
else
    left_value = 1;
    right_value = 0;
end

distance_left = hypot(max(x, 0), p - left_value);
distance_right = hypot(min(x, 0), p - right_value);

lower_value = min(left_value, right_value);
upper_value = max(left_value, right_value);
distance_to_jump_interval = max([ ...
    lower_value - p, ...
    p - upper_value, ...
    zeros(size(p))], [], 2);
distance_jump = hypot(x, distance_to_jump_interval);

magnitude = min([ ...
    distance_left, distance_right, distance_jump], [], 2);
reference_value = left_value * ones(size(x));
reference_value(x >= 0) = right_value;
orientation = sign(p - reference_value);
orientation(orientation == 0) = 1;
values = magnitude .* orientation;
end
