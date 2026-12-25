function Pr = solve_hyperbolic_2d(config)
%SOLVE_HYPERBOLIC_2D Solve paper Example 2 (2D hyperbolic equation).

if config.output.close_figures
    close all
end

validateattributes(config.case_id, {'numeric'}, ...
    {'scalar', 'integer', '>=', 1, '<=', 2});
Pr.I = config.case_id;
Pr.T = config.final_time;
Pr.activation_name = "gaussian";
Pr.evaluation_chunk_size = config.evaluation_chunk_size;

rng(config.seed);

Pr = exact_solution(Pr);
Pr = apply_parameter_overrides(Pr, config.parameters);
Pr = configure_sketching(Pr, config);
Pr = configure_plot_filter(Pr, config);
Pr = activation(Pr);
[Pr.r1, Pr.frequency_search.r1] = ...
    select_initial_frequency(Pr);
Pr.r = Pr.r1;
Pr = sample_points(Pr, "init", "unbounded");
Pr = build_mesh(Pr);

stage_timer = tic;

Pr.W = sample_anisotropic_weights(Pr.r, Pr.m);
Pr.b = [ ...
    unifrnd(0, Pr.T, 1, Pr.m);
    unifrnd(Pr.r_x1, Pr.r_x2, 1, Pr.m);
    unifrnd(Pr.r_x1, Pr.r_x2, 1, Pr.m);
    unifrnd(Pr.r_p1, Pr.r_p2, 1, Pr.m)];
Pr.b = -sum(Pr.b .* Pr.W, 1);

Fb = boundary_values(Pr);
[Pr.Ur, sketch_info] = solve_sketched_transport_system(Pr, Fb);
Pr = record_sketching_info(Pr, sketch_info, "normal");
predictor = @(points) evaluate_network( ...
    points, Pr.W, Pr.b, Pr.Ur, Pr.atv, Pr.evaluation_chunk_size);

Pr = record_solve_stage_time(Pr, "normal", toc(stage_timer));

plot_exact_surfaces(Pr);
Pr = plot_level_set_snapshots(Pr);

Pr = record_error_plot(Pr, config, predictor, "normal");

if config.stages.adaptive
    query = [Pr.tttt(:), Pr.xxxx1(:), Pr.xxxx2(:), Pr.pppp(:)];
    Pr.V = evaluate_network(query, Pr.W, Pr.b, Pr.Ur, ...
        Pr.atv, Pr.evaluation_chunk_size);
    Pr = sample_points(Pr, "zero", "unbounded");

    stage_timer = tic;
    Fb = boundary_values(Pr);

    fprintf("number of points near zero level set: %d + %d\n", Pr.ni, Pr.nb);

    [Pr.Ur, sketch_info] = solve_sketched_transport_system(Pr, Fb);
    Pr = record_sketching_info(Pr, sketch_info, "adaptive");
    predictor = @(points) evaluate_network( ...
        points, Pr.W, Pr.b, Pr.Ur, Pr.atv, ...
        Pr.evaluation_chunk_size);

    Pr = record_solve_stage_time(Pr, "adaptive", toc(stage_timer));

    Pr = plot_level_set_snapshots(Pr);
    Pr = record_error_plot(Pr, config, predictor, "adaptive");
end

if Pr.I == 2
    Pr = compute_growth_solution(Pr, config);
end
end

function Fb = boundary_values(Pr)
if Pr.I == 1
    Fb = -Pr.ptbp + Pr.u0(Pr.ptbx);
else
    Fb = -signed_distance(Pr);
end
end

function Ai = transport_matrix(Pr, points, momentum)
Ai = (Pr.W(1, :) + momentum .* (Pr.W(2, :) + Pr.W(3, :))) .* ...
    Pr.diff1_atv(points * Pr.W + Pr.b);
end

function [solution, diagnostics] = solve_sketched_transport_system(Pr, Fb)
row_count = Pr.ni + Pr.nb;
feature_count = size(Pr.W, 2);
row_evaluator = @(indices) augmented_transport_rows(Pr, Fb, indices);
[matrix, rhs, diagnostics] = build_sketched_least_squares( ...
    row_count, feature_count, row_evaluator, ...
    Pr.sketching.sketched_row_count, ...
    Pr.sketching.source_rows_per_sketched_row);
solution = solve_least_squares(matrix, rhs);
end

function [matrix, rhs] = augmented_transport_rows(Pr, Fb, indices)
row_count = numel(indices);
feature_count = size(Pr.W, 2);
matrix = zeros(row_count, feature_count);
rhs = zeros(row_count, 1);
chunk_size = min(1000, Pr.evaluation_chunk_size);

interior_positions = find(indices <= Pr.ni);
for first = 1:chunk_size:numel(interior_positions)
    last = min(first + chunk_size - 1, numel(interior_positions));
    positions = interior_positions(first:last);
    source_rows = indices(positions);
    matrix(positions, :) = transport_matrix( ...
        Pr, Pr.pti(source_rows, :), Pr.ptip(source_rows));
end

boundary_positions = find(indices > Pr.ni);
for first = 1:chunk_size:numel(boundary_positions)
    last = min(first + chunk_size - 1, numel(boundary_positions));
    positions = boundary_positions(first:last);
    source_rows = indices(positions) - Pr.ni;
    matrix(positions, :) = ...
        -Pr.eta * Pr.atv(Pr.ptb(source_rows, :) * Pr.W + Pr.b);
    rhs(positions) = Pr.eta * Fb(source_rows);
end
end

function Pr = record_sketching_info(Pr, diagnostics, stage)
diagnostics.stage = string(stage);
if ~isfield(Pr.sketching, "stages")
    Pr.sketching.stages = diagnostics;
else
    Pr.sketching.stages(end + 1) = diagnostics;
end
fprintf( ...
    "sketching %s: %d -> %d rows, %d source rows per sketch\n", ...
    stage, diagnostics.original_row_count, ...
    diagnostics.sketched_row_count, diagnostics.rows_per_sketch);
end

function Pr = configure_sketching(Pr, config)
defaults = struct( ...
    "sketched_row_count", 2 * Pr.m, ...
    "source_rows_per_sketched_row", 8);
if isfield(config, "sketching")
    settings = merge_structs(defaults, config.sketching);
else
    settings = defaults;
end

known_fields = string(fieldnames(defaults));
provided_fields = string(fieldnames(settings));
unknown_fields = setdiff(provided_fields, known_fields);
if ~isempty(unknown_fields)
    error("agrann:UnknownSketchingParameter", ...
        "Unknown sketching parameter(s): %s", ...
        strjoin(unknown_fields, ", "));
end

validateattributes(settings.sketched_row_count, {'numeric'}, ...
    {'scalar', 'integer', '>=', Pr.m});
validateattributes(settings.source_rows_per_sketched_row, {'numeric'}, ...
    {'scalar', 'integer', 'positive'});
Pr.sketching = settings;
end

function Pr = configure_plot_filter(Pr, config)
defaults = struct("minimum_component_area_ratio", 0.50);
if isfield(config, "plot_filter")
    settings = merge_structs(defaults, config.plot_filter);
else
    settings = defaults;
end

known_fields = string(fieldnames(defaults));
provided_fields = string(fieldnames(settings));
unknown_fields = setdiff(provided_fields, known_fields);
if ~isempty(unknown_fields)
    error("agrann:UnknownPlotFilterParameter", ...
        "Unknown plot-filter parameter(s): %s", ...
        strjoin(unknown_fields, ", "));
end
validateattributes(settings.minimum_component_area_ratio, {'numeric'}, ...
    {'scalar', 'real', 'finite', '>=', 0, '<=', 1});
Pr.plot_filter = settings;
boundary_padding_grid_cells = 1;
spatial_spacing = (Pr.r_x2 - Pr.r_x1) / max(Pr.nlf - 1, 1);
level_spacing = (Pr.r_p2 - Pr.r_p1) / max(Pr.nlf - 1, 1);
spatial_padding = boundary_padding_grid_cells * spatial_spacing;
level_padding = boundary_padding_grid_cells * level_spacing;
Pr.plot_filter.area_evaluation_bounds = [ ...
    Pr.D(3), Pr.D(4), ...
    Pr.D(3), Pr.D(4), ...
    Pr.D(5), Pr.D(6)];
Pr.plot_filter.display_bounds = [ ...
    max(Pr.r_x1, Pr.D(3) - spatial_padding), ...
    min(Pr.r_x2, Pr.D(4) + spatial_padding), ...
    max(Pr.r_x1, Pr.D(3) - spatial_padding), ...
    min(Pr.r_x2, Pr.D(4) + spatial_padding), ...
    max(Pr.r_p1, Pr.D(5) - level_padding), ...
    min(Pr.r_p2, Pr.D(6) + level_padding)];
end

function plot_exact_surfaces(Pr)
times = [0, Pr.T];
for index = 1:numel(times)
    time = times(index);
    figure
    P = Pr.real_x(time, [Pr.xx1(:), Pr.xx2(:)]);
    surf( ...
        reshape(P(:, 1), 100, 100), ...
        reshape(P(:, 2), 100, 100), ...
        reshape(Pr.real_u(time, [Pr.xx1(:), Pr.xx2(:)]), 100, 100), ...
        EdgeColor="none")
    if Pr.I == 1
        axis([-1, 1, -1, 1, -1, 1])
    else
        axis([-1, 1, -1, 1, -1.2, 0.8])
    end
end
end

function Pr = plot_level_set_snapshots(Pr)
times = [0, Pr.T];
for index = 1:numel(times)
    time = times(index);
    query = [ ...
        time * ones(numel(Pr.xxx1), 1), ...
        Pr.xxx1(:), Pr.xxx2(:), Pr.ppp(:)];
    Pr.V = reshape(evaluate_network(query, Pr.W, Pr.b, Pr.Ur, ...
        Pr.atv, Pr.evaluation_chunk_size), Pr.nlf, Pr.nlf, Pr.nlf);
    plot_level_set(time, Pr);
end
end

function Pr = compute_growth_solution(Pr, config)
%COMPUTE_GROWTH_SOLUTION Add localized features at high-residual points.

growth = config.growth;
iterations = growth.zero_level_iterations;
layer_count = growth.layer_count;
neurons = growth.neurons_per_layer;

frequency_points = [ ...
    Pr.tttt(:), Pr.xxxx1(:), Pr.xxxx2(:), Pr.pppp(:)];
frequency_residual = evaluate_transport_residual_nd( ...
    frequency_points, Pr.W, Pr.b, Pr.Ur, Pr.diff1_atv, ...
    @hyperbolic_2d_operator_coefficients, ...
    Pr.evaluation_chunk_size);
frequency_axes = { ...
    linspace(0, Pr.T, Pr.nlf), ...
    linspace(Pr.r_x1, Pr.r_x2, Pr.nlf), ...
    linspace(Pr.r_x1, Pr.r_x2, Pr.nlf), ...
    linspace(Pr.r_p1, Pr.r_p2, Pr.nlf)};
[Pr.r2, Pr.frequency_search.r2] = ...
    select_anisotropic_frequency_bound_nd( ...
        frequency_axes, frequency_residual, ...
        @hyperbolic_2d_operator_coefficients, "residual", "none");

P = find_zero_level_set_3d(Pr, iterations);
m2 = neurons(1);
[atv0, diff1_atv0, ~] = wavelet_basis(0);
[atv2, diff1_atv2, ~] = wavelet_basis(0);

surface_residual = evaluate_transport_residual_nd( ...
    P, Pr.W, Pr.b, Pr.Ur, Pr.diff1_atv, ...
    @hyperbolic_2d_operator_coefficients, ...
    Pr.evaluation_chunk_size);
[~, order] = sort(abs(surface_residual));
err_pt = P(order(end - m2 + 1:end), :);

stage_timer = tic;
GV.atv1 = @(x) Pr.atv(x);
GD1.atv1 = @(x) Pr.diff1_atv(x);
GV.atv2 = @(x) atv2(x);
GD1.atv2 = @(x) diff1_atv2(x);
GV.atv0 = @(x) atv0(x);
GD1.atv0 = @(x) diff1_atv0(x);
GV.W1 = Pr.W;
GV.b1 = Pr.b;

GV.H02 = sample_anisotropic_weights(Pr.r2, m2);
H2 = sqrt(sum(GV.H02 .^ 2, 1));
GV.Xerr2 = err_pt';
GV.W2 = Pr.Ur * H2;
GV.b2 = -(Pr.atv(err_pt * Pr.W + Pr.b) * Pr.Ur)' .* H2;

PHI20 = @(x) localized_feature_2(x, Pr, GV, err_pt, atv0, atv2);
Fb = boundary_values(Pr);
[Pr.Ur, sketch_info] = solve_sketched_growth_system( ...
    Pr, Fb, GV, GD1, PHI20, []);
Pr = record_sketching_info(Pr, sketch_info, "growth_2_layers");
Pr = record_solve_stage_time( ...
    Pr, "growth_2_layers", toc(stage_timer));

PHI1 = @(x) Pr.atv(x * Pr.W + Pr.b);
PHI2 = @(x) [PHI1(x), PHI20(x)];
raw_predictor2 = @(x) evaluate_growth(x, GV, Pr.Ur, 2);
predictor = @(x) evaluate_function_in_chunks( ...
    raw_predictor2, x, Pr.evaluation_chunk_size);
Pr = plot_growth_snapshots(Pr, predictor);
Pr = record_error_plot( ...
    Pr, config, predictor, "growth_2_layers");

if layer_count < 3
    return
end

P = find_zero_level_set_3d_alternative( ...
    Pr, iterations, predictor);
surface_residual = evaluate_growth_residual( ...
    P, Pr, GV, GD1, false, Pr.Ur);

m3 = neurons(2);
[~, order] = sort(abs(surface_residual));
err_pt = P(order(end - m3 + 1:end), :);
stage_timer = tic;
GV.atv3 = @(x) Pr.atv(x);
GD1.atv3 = @(x) Pr.diff1_atv(x);
% Both growth steps use the frequency bound estimated after adaptation.
Pr.r3 = Pr.r2;
GV.H03 = sample_anisotropic_weights(Pr.r3, m3);
H3 = sqrt(sum(GV.H03 .^ 2, 1));
GV.Xerr3 = err_pt';
GV.W3 = Pr.Ur * H3;
GV.b3 = -(PHI2(err_pt) * Pr.Ur)' .* H3;

PHI30 = @(x) localized_feature_3(x, PHI2, GV, err_pt, atv0);
[Pr.Ur, sketch_info] = solve_sketched_growth_system( ...
    Pr, Fb, GV, GD1, PHI20, PHI30);
Pr = record_sketching_info(Pr, sketch_info, "growth_3_layers");
Pr = record_solve_stage_time( ...
    Pr, "growth_3_layers", toc(stage_timer));

raw_predictor3 = @(x) evaluate_growth(x, GV, Pr.Ur, 3);
predictor = @(x) evaluate_function_in_chunks( ...
    raw_predictor3, x, Pr.evaluation_chunk_size);
Pr = plot_growth_snapshots(Pr, predictor);
Pr = record_error_plot( ...
    Pr, config, predictor, "growth_3_layers");
end

function values = evaluate_growth(points, network, coefficients, layers)
% Reuse the preceding feature columns for all subsequent layers.
features = network.atv1(points * network.W1 + network.b1);
for layer = 2:layers
    centers = network.("Xerr" + layer);
    scales = network.("H0" + layer);
    gate = network.atv0(scales(1, :) .* (points(:, 1) - centers(1, :)));
    for axis = 2:size(points, 2)
        delta = points(:, axis) - centers(axis, :);
        gate = gate .* network.atv0(scales(axis, :) .* delta);
    end
    activation = network.("atv" + layer);
    inputs = features * network.("W" + layer) + network.("b" + layer);
    features = [features, gate .* activation(inputs)]; %#ok<AGROW>
end
values = features * coefficients;
end

function Pr = plot_growth_snapshots(Pr, predictor)
times = [0, Pr.T];
for index = 1:numel(times)
    time = times(index);
    query = [ ...
        time * ones(numel(Pr.xxx1), 1), ...
        Pr.xxx1(:), Pr.xxx2(:), Pr.ppp(:)];
    Pr.V = reshape( ...
        predictor(query), Pr.nlf, Pr.nlf, Pr.nlf);
    plot_level_set(time, Pr);
end
end

function [solution, diagnostics] = solve_sketched_growth_system( ...
    Pr, Fb, GV, derivative_template, PHI20, PHI30)
include_third_layer = ~isempty(PHI30);
feature_count = size(Pr.W, 2) + size(GV.H02, 2);
if include_third_layer
    feature_count = feature_count + size(GV.H03, 2);
end
row_evaluator = @(indices) growth_augmented_rows( ...
    Pr, Fb, indices, GV, derivative_template, ...
    PHI20, PHI30);
[matrix, rhs, diagnostics] = build_sketched_least_squares( ...
    Pr.ni + Pr.nb, feature_count, row_evaluator, ...
    Pr.sketching.sketched_row_count, ...
    Pr.sketching.source_rows_per_sketched_row, ...
    min(1000, Pr.evaluation_chunk_size));
solution = solve_least_squares(matrix, rhs);
end

function [matrix, rhs] = growth_augmented_rows( ...
    Pr, Fb, indices, GV, derivative_template, PHI20, PHI30)
include_third_layer = ~isempty(PHI30);
feature_count = size(Pr.W, 2) + size(GV.H02, 2);
if include_third_layer
    feature_count = feature_count + size(GV.H03, 2);
end
row_count = numel(indices);
matrix = zeros(row_count, feature_count);
rhs = zeros(row_count, 1);
chunk_size = min(1000, Pr.evaluation_chunk_size);

interior_positions = find(indices <= Pr.ni);
for first = 1:chunk_size:numel(interior_positions)
    last = min(first + chunk_size - 1, numel(interior_positions));
    positions = interior_positions(first:last);
    source_rows = indices(positions);
    points = Pr.pti(source_rows, :);
    momentum = Pr.ptip(source_rows);
    matrix(positions, :) = growth_interior_features( ...
        points, momentum, Pr, GV, derivative_template, ...
        include_third_layer);
end

boundary_positions = find(indices > Pr.ni);
for first = 1:chunk_size:numel(boundary_positions)
    last = min(first + chunk_size - 1, numel(boundary_positions));
    positions = boundary_positions(first:last);
    source_rows = indices(positions) - Pr.ni;
    points = Pr.ptb(source_rows, :);
    if include_third_layer
        boundary_features = [ ...
            Pr.atv(points * Pr.W + Pr.b), ...
            PHI20(points), PHI30(points)];
    else
        boundary_features = [ ...
            Pr.atv(points * Pr.W + Pr.b), PHI20(points)];
    end
    matrix(positions, :) = -Pr.eta * boundary_features;
    rhs(positions) = Pr.eta * Fb(source_rows);
end
end

function features = growth_interior_features( ...
    points, momentum, Pr, GV, derivative_template, ...
    include_third_layer)
base_features = transport_matrix(Pr, points, momentum);
[GT, current_GV] = compute_growth_derivatives( ...
    points, 1, [], GV);
[GT, current_GV] = compute_growth_derivatives( ...
    points, 2, GT, current_GV);
current_derivatives = derivative_template;
[current_derivatives, ~] = growth_derivative_part( ...
    points, GT, current_GV, current_derivatives, [], [1, 2, 1]);
[current_derivatives, ~] = growth_derivative_part( ...
    points, GT, current_GV, current_derivatives, [], [1, 2, 2]);
[current_derivatives, ~] = growth_derivative_part( ...
    points, GT, current_GV, current_derivatives, [], [1, 2, 3]);
second_layer_features = ...
    current_derivatives.y2.x1 + momentum .* ( ...
        current_derivatives.y2.x2 + current_derivatives.y2.x3);
features = [base_features, second_layer_features];

if include_third_layer
    [GT, current_GV] = compute_growth_derivatives( ...
        points, 3, GT, current_GV);
    [current_derivatives, ~] = growth_derivative_part( ...
        points, GT, current_GV, current_derivatives, [], [1, 3, 1]);
    [current_derivatives, ~] = growth_derivative_part( ...
        points, GT, current_GV, current_derivatives, [], [1, 3, 2]);
    [current_derivatives, ~] = growth_derivative_part( ...
        points, GT, current_GV, current_derivatives, [], [1, 3, 3]);
    third_layer_features = ...
        current_derivatives.y3.x1 + momentum .* ( ...
            current_derivatives.y3.x2 + current_derivatives.y3.x3);
    features = [features, third_layer_features];
end
end

function residual = evaluate_growth_residual( ...
    points, Pr, GV, derivative_template, ...
    include_third_layer, coefficients)
chunk_size = min(1000, Pr.evaluation_chunk_size);
residual = zeros(size(points, 1), size(coefficients, 2));
for first = 1:chunk_size:size(points, 1)
    last = min(first + chunk_size - 1, size(points, 1));
    rows = first:last;
    residual(rows, :) = growth_interior_features( ...
        points(rows, :), points(rows, 4), ...
        Pr, GV, derivative_template, include_third_layer) * ...
        coefficients;
end
end

function values = localized_feature_2(x, Pr, GV, centers, atv0, atv2)
values = atv0(GV.H02(1, :) .* (x(:, 1) - centers(:, 1)')) .* ...
    atv0(GV.H02(2, :) .* (x(:, 2) - centers(:, 2)')) .* ...
    atv0(GV.H02(3, :) .* (x(:, 3) - centers(:, 3)')) .* ...
    atv0(GV.H02(4, :) .* (x(:, 4) - centers(:, 4)')) .* ...
    atv2(Pr.atv(x * Pr.W + Pr.b) * GV.W2 + GV.b2);
end

function values = localized_feature_3(x, PHI2, GV, centers, atv0)
values = atv0(GV.H03(1, :) .* (x(:, 1) - centers(:, 1)')) .* ...
    atv0(GV.H03(2, :) .* (x(:, 2) - centers(:, 2)')) .* ...
    atv0(GV.H03(3, :) .* (x(:, 3) - centers(:, 3)')) .* ...
    atv0(GV.H03(4, :) .* (x(:, 4) - centers(:, 4)')) .* ...
    GV.atv3(PHI2(x) * GV.W3 + GV.b3);
end

function Pr = record_error_plot(Pr, config, predictor, stage)
error_plot = analyze_spacetime_error( ...
    Pr, predictor, config.error_plot, stage);
if ~isfield(Pr, "error_plots")
    Pr.error_plots = error_plot;
else
    Pr.error_plots(end + 1) = error_plot;
end
end

function [rho, diagnostics] = select_initial_frequency(Pr)
x_axis = linspace(Pr.r_x1, Pr.r_x2, Pr.nlf);
p_axis = linspace(Pr.r_p1, Pr.r_p2, Pr.nlf);
[x1, x2, p] = ndgrid(x_axis, x_axis, p_axis);
if Pr.I == 1
    target = p - reshape(Pr.u0([x1(:), x2(:)]), size(p));
    preprocessing = "none";
else
    initial_problem = Pr;
    initial_problem.ptbx = [x1(:), x2(:)];
    initial_problem.ptbp = p(:);
    target = reshape(signed_distance(initial_problem), size(p));
    for dimension = 1:3
        target = smoothdata(target, dimension, "gaussian", 5);
    end
    preprocessing = "separable_gaussian_window_5";
end
axes = {linspace(0, Pr.T, Pr.nlf), x_axis, x_axis, p_axis};
[rho, diagnostics] = select_anisotropic_frequency_bound_nd( ...
    axes, target, @hyperbolic_2d_operator_coefficients, ...
    "initial", preprocessing);
end

function weights = sample_anisotropic_weights(bounds, count)
bounds = reshape(bounds, [], 1);
weights = zeros(numel(bounds), count);
for dimension = 1:numel(bounds)
    weights(dimension, :) = unifrnd( ...
        -bounds(dimension), bounds(dimension), 1, count);
end
end

function coefficients = hyperbolic_2d_operator_coefficients(points)
momentum = points(:, 4);
coefficients = [ ...
    ones(size(momentum)), momentum, momentum, zeros(size(momentum))];
end
