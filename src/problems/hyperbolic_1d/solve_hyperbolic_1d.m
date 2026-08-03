function Pr = solve_hyperbolic_1d(config)
%SOLVE_HYPERBOLIC_1D Solve paper Example 1 (1D hyperbolic equation).
%
% Case selection and stage selection are explicit configuration values.

if config.output.close_figures
    close all
end

validateattributes(config.case_id, {'numeric'}, ...
    {'scalar', 'integer', '>=', 1, '<=', 4});
Pr.T = config.final_time;
Pr.coeff = config.coefficient;
Pr.i = config.case_id;
Pr.activation_name = "gaussian";

rng(config.seed);

Pr = exact_solution(Pr);
Pr = apply_parameter_overrides(Pr, config.parameters);
Pr = configure_sketching(Pr, config);
Pr = configure_plot_filter(Pr, config);
if ~config.stages.adaptive
    Pr.I = 0;
end
Pr = activation(Pr);
[Pr.r1, Pr.frequency_search.r1] = ...
    select_initial_frequency(Pr);
Pr.r = Pr.r1;
Pr = sample_points(Pr, "init2", "unbounded");
Pr = build_mesh(Pr);

stage_timer = tic;

Pr.W = sample_anisotropic_weights(Pr.r, Pr.m);
Pr.b = [unifrnd(0, Pr.T, 1, Pr.m); unifrnd(Pr.r_x1, Pr.r_x2, 1, Pr.m); unifrnd(Pr.r_p1, Pr.r_p2, 1, Pr.m)];
Pr.b = - sum(Pr.b .* Pr.W, 1);

if Pr.i ~= 2 && Pr.i ~= 3
    Fb = - Pr.ptbp + Pr.u0(Pr.ptbx);
else
    Fb = -signed_distance(Pr);
end

[Pr.Ur, sketch_info] = solve_sketched_base_system(Pr, Fb);
Pr = record_sketching_stage(Pr, sketch_info, "normal");
predictor = @(points) Pr.atv(points * Pr.W + Pr.b) * Pr.Ur;

Pr = record_solve_stage_time(Pr, "normal", toc(stage_timer));

Pr.V = reshape(Pr.atv([0 * ones(numel(Pr.xx), 1) Pr.xx(:) Pr.pp(:)] * Pr.W + Pr.b) * Pr.Ur, Pr.nlf, Pr.nlf);
plot_level_set(2, 0, Pr);
Pr.V = reshape(Pr.atv([Pr.T / 2 * ones(numel(Pr.xx), 1) Pr.xx(:) Pr.pp(:)] * Pr.W + Pr.b) * Pr.Ur, Pr.nlf, Pr.nlf);
plot_level_set(2, Pr.T / 2, Pr);
Pr.V = reshape(Pr.atv([Pr.T * ones(numel(Pr.xx), 1) Pr.xx(:) Pr.pp(:)] * Pr.W + Pr.b) * Pr.Ur, Pr.nlf, Pr.nlf);
plot_level_set(2, Pr.T, Pr);

has_adaptive_stage = Pr.I > 0;

for i = 1 : Pr.I
    Pr.V = Pr.atv([Pr.ttt(:) Pr.xxx(:) Pr.ppp(:)] * Pr.W + Pr.b) * Pr.Ur;
    plot_level_set(3, 0, Pr);

    Pr = sample_points(Pr, "zero", "unbounded");
    if i == 1
        Pr = record_error_plot(Pr, config, predictor, "normal");
    end
    stage_timer = tic;
    
    if Pr.i ~= 2 && Pr.i ~= 3
        Fb = - Pr.ptbp + Pr.u0(Pr.ptbx);
    else
        Fb = -signed_distance(Pr);
    end

    fprintf('it = %d, number of points near zero level set: %d + %d\n', i, Pr.ni, Pr.nb);

    [Pr.Ur, sketch_info] = solve_sketched_base_system(Pr, Fb);
    Pr = record_sketching_stage( ...
        Pr, sketch_info, "adaptive_" + string(i));
    predictor = @(points) Pr.atv(points * Pr.W + Pr.b) * Pr.Ur;

    Pr = record_solve_stage_time( ...
        Pr, "adaptive_" + string(i), toc(stage_timer));
    
    Pr.V = reshape(Pr.atv([0 * ones(numel(Pr.xx), 1) Pr.xx(:) Pr.pp(:)] * Pr.W + Pr.b) * Pr.Ur, Pr.nlf, Pr.nlf);
    plot_level_set(2, 0, Pr);
    Pr.V = reshape(Pr.atv([Pr.T / 2 * ones(numel(Pr.xx), 1) Pr.xx(:) Pr.pp(:)] * Pr.W + Pr.b) * Pr.Ur, Pr.nlf, Pr.nlf);
    plot_level_set(2, Pr.T / 2, Pr);
    Pr.V = reshape(Pr.atv([Pr.T * ones(numel(Pr.xx), 1) Pr.xx(:) Pr.pp(:)] * Pr.W + Pr.b) * Pr.Ur, Pr.nlf, Pr.nlf);
    plot_level_set(2, Pr.T, Pr);

end

if ~config.stages.growth
    if has_adaptive_stage
        Pr = record_error_plot(Pr, config, predictor, "adaptive");
    else
        Pr = record_error_plot(Pr, config, predictor, "normal");
    end
    return
end

if ~has_adaptive_stage
    Pr = record_error_plot(Pr, config, predictor, "normal");
end

m = [Pr.m, Pr.m2];

[atv0, diff1_atv0, ~] = wavelet_basis(0);
[atv2, diff1_atv2, ~] = wavelet_basis(0);

% atv2 = @(x) (sign(x) + 1) / 2 .* x + (sign(x) + 1) / 2;
% atv2 = @(x) (sign(x) + 1) / 2 .* x;
% diff1_atv2 = @(x) (sign(x) + 1) / 2;

Pr.V = Pr.atv([Pr.ttt(:) Pr.xxx(:) Pr.ppp(:)] * Pr.W + Pr.b) * Pr.Ur;
frequency_axes = { ...
    linspace(0, Pr.T, Pr.nlf), ...
    linspace(Pr.r_x1, Pr.r_x2, Pr.nlf), ...
    linspace(Pr.r_p1, Pr.r_p2, Pr.nlf)};
[frequency_t, frequency_x, frequency_p] = ndgrid(frequency_axes{:});
frequency_points = [ ...
    frequency_t(:), frequency_x(:), frequency_p(:)];
frequency_residual = evaluate_transport_residual( ...
    Pr, frequency_points, config.error_plot.evaluation_chunk_size);
[Pr.r2, Pr.frequency_search.r2] = ...
    select_anisotropic_frequency_bound_nd( ...
        frequency_axes, frequency_residual, ...
        @(points) hyperbolic_1d_operator_coefficients(points, Pr), ...
        "residual", "none");
grad_random = Pr.r2;
s = plot_level_set(3, -1, Pr);
if has_adaptive_stage
    Pr = record_error_plot(Pr, config, predictor, "adaptive");
end
stage_timer = tic;
% plot_level_set(4, 0, Pr);

% s.vertices = [s.vertices; repmat(s.vertices, 9, 1) + normrnd(0, 0.01, 9 * size(s.vertices, 1), 3)];

Diff1 = Pr.diff1_atv([s.vertices(:, 3), s.vertices(:, 1), s.vertices(:, 2)] * Pr.W + Pr.b);
As = Pr.W(1, :) .* Diff1 + ...
     Pr.P(s.vertices(:, 2)) .* Pr.W(2, :) .* Diff1 - ...
     Pr.Q(s.vertices(:, 3), s.vertices(:, 1), s.vertices(:, 2)) .* Pr.W(3, :) .* Diff1;

% [~, I] = sort(abs(Ai * Pr.Ur)); err_pt = Pr.pti(I(end - m(2) + 1:end), :);
[~, I] = sort(abs(As * Pr.Ur)); err_pt = s.vertices(I(end - m(2) + 1:end), [3 1 2]);
% [~, I] = sort((Pr.W(1, :) .* Pr.diff1_atv([s.vertices(:, 3), s.vertices(:, 1), s.vertices(:, 2)] * Pr.W + Pr.b) * Pr.Ur) .^ 2); err_pt = s.vertices(I(end - m(2) + 1:end), [3 1 2]);
% % % hold on
% % % scatter3(err_pt(:, 2), err_pt(:, 3), err_pt(:, 1), 'red')

GV.atv1 = @(x) Pr.atv(x);
GD1.atv1 = @(x) Pr.diff1_atv(x);
GV.atv2 = @(x) atv2(x);
GD1.atv2 = @(x) diff1_atv2(x);
GV.atv0 = @(x) atv0(x);
GD1.atv0 = @(x) diff1_atv0(x);

GV.W1 = Pr.W;
GV.b1 = Pr.b;

GV.H02 = sample_anisotropic_weights(grad_random, m(2));
H2 = sqrt(sum(GV.H02 .^ 2, 1));
GV.Xerr2 = err_pt';
GV.W2 = Pr.Ur * H2;
GV.b2 = - (Pr.atv(err_pt * Pr.W + Pr.b) * Pr.Ur)' .* H2;

PHI20 = @(x) atv0(GV.H02(1, :) .* (x(:, 1) - err_pt(:, 1)')) .* atv0(GV.H02(2, :) .* (x(:, 2) - err_pt(:, 2)')) .* atv0(GV.H02(3, :) .* (x(:, 3) - err_pt(:, 3)')) .* atv2(Pr.atv(x * Pr.W + Pr.b) * GV.W2 + GV.b2);

[Pr.Ur, sketch_info] = solve_sketched_growth_system( ...
    Pr, Fb, GV, GD1, PHI20, []);
Pr = record_sketching_stage( ...
    Pr, sketch_info, "growth_2_layers");

Pr = record_solve_stage_time( ...
    Pr, "growth_2_layers", toc(stage_timer));

PHI1 = @(x) Pr.atv(x * Pr.W + Pr.b);
PHI2 = @(x) [PHI1(x) PHI20(x)];
predictor = @(x) PHI2(x) * Pr.Ur;

V0 = reshape(PHI2([0 * ones(numel(Pr.xx), 1) Pr.xx(:) Pr.pp(:)]) * Pr.Ur, Pr.nlf, Pr.nlf);
figure
hold on
reference_x = Pr.x;
reference_level = Pr.u0(Pr.x);
plot(reference_x, reference_level, 'r', LineWidth=1.5);
[~, D] = knnsearch([Pr.ttt(Pr.ind) Pr.xxx(Pr.ind) Pr.ppp(Pr.ind)], [0 * ones(size(Pr.xx(:)))  Pr.xx(:) Pr.pp(:)]);
I = D < sqrt(((Pr.r_x2 - Pr.r_x1) / Pr.nlf) ^ 2 + ((Pr.r_p2 - Pr.r_p1) / Pr.nlf) ^ 2) / 2;
V0(~I) = nan;
if Pr.i == 3
    V0(Pr.xx < -1) = nan;
end
plot_filtered_zero_contour( ...
    Pr.xx, Pr.pp, V0, reference_x, reference_level, 1.5);
axis(Pr.D(1:4))


V0 = reshape(PHI2([Pr.T / 2 * ones(numel(Pr.xx), 1) Pr.xx(:) Pr.pp(:)]) * Pr.Ur, Pr.nlf, Pr.nlf);
figure
hold on
reference_x = Pr.real_x(Pr.T / 2, Pr.x);
reference_level = Pr.real_u(Pr.T / 2, Pr.x);
plot(reference_x, reference_level, 'r', LineWidth=1.5);
[~, D] = knnsearch([Pr.ttt(Pr.ind) Pr.xxx(Pr.ind) Pr.ppp(Pr.ind)], [Pr.T / 2 * ones(size(Pr.xx(:)))  Pr.xx(:) Pr.pp(:)]);
I = D < sqrt(((Pr.r_x2 - Pr.r_x1) / Pr.nlf) ^ 2 + ((Pr.r_p2 - Pr.r_p1) / Pr.nlf) ^ 2) / 2;
V0(~I) = nan;
if Pr.i == 3
    V0(Pr.xx < Pr.T / 2 - 1) = nan;
end
plot_filtered_zero_contour( ...
    Pr.xx, Pr.pp, V0, reference_x, reference_level, 1.5);
axis(Pr.D(1:4))

V0 = reshape(PHI2([Pr.T * ones(numel(Pr.xx), 1) Pr.xx(:) Pr.pp(:)]) * Pr.Ur, Pr.nlf, Pr.nlf);
figure
hold on
reference_x = Pr.real_x(Pr.T, Pr.x);
reference_level = Pr.real_u(Pr.T, Pr.x);
plot(reference_x, reference_level, 'r', LineWidth=1.5);
[~, D] = knnsearch([Pr.ttt(Pr.ind) Pr.xxx(Pr.ind) Pr.ppp(Pr.ind)], [Pr.T * ones(size(Pr.xx(:)))  Pr.xx(:) Pr.pp(:)]);
I = D < sqrt(((Pr.r_x2 - Pr.r_x1) / Pr.nlf) ^ 2 + ((Pr.r_p2 - Pr.r_p1) / Pr.nlf) ^ 2) / 2;
V0(~I) = nan;
if Pr.i == 3
    V0(Pr.xx < Pr.T - 1) = nan;
end
plot_filtered_zero_contour( ...
    Pr.xx, Pr.pp, V0, reference_x, reference_level, 1.5);
axis(Pr.D(1:4))

Pr.V = PHI2([Pr.ttt(:) Pr.xxx(:) Pr.ppp(:)]) * Pr.Ur;
plot_level_set(3, -1, Pr);

% The former commented third-layer prototype is now an explicit stage.
if isfield(config.stages, "growth_layers") && config.stages.growth_layers >= 3
    stage_timer = tic;
    m3 = config.growth.third_layer_neurons;
    grad_random3 = config.growth.third_layer_random_range;
    if m3 > size(err_pt, 1)
        error("agrann:InsufficientGrowthCenters", ...
            "third_layer_neurons (%d) exceeds available centers (%d).", ...
            m3, size(err_pt, 1));
    end

    GV.atv3 = @(x) atv2(x);
    GD1.atv3 = @(x) diff1_atv2(x);
    GV.H03 = unifrnd(-grad_random3, grad_random3, 3, m3);
    H3 = sqrt(sum(GV.H03 .^ 2, 1));
    err_pt3 = err_pt(end - m3 + 1:end, :);
    GV.Xerr3 = err_pt3';
    GV.W3 = Pr.Ur * H3;
    GV.b3 = -(PHI2(err_pt3) * Pr.Ur)' .* H3;

    PHI30 = @(x) ...
        atv0(GV.H03(1, :) .* (x(:, 1) - err_pt3(:, 1)')) .* ...
        atv0(GV.H03(2, :) .* (x(:, 2) - err_pt3(:, 2)')) .* ...
        atv0(GV.H03(3, :) .* (x(:, 3) - err_pt3(:, 3)')) .* ...
        GV.atv3(PHI2(x) * GV.W3 + GV.b3);

    [Pr.Ur, sketch_info] = solve_sketched_growth_system( ...
        Pr, Fb, GV, GD1, PHI20, PHI30);
    Pr = record_sketching_stage( ...
        Pr, sketch_info, "growth_3_layers");
    Pr = record_solve_stage_time( ...
        Pr, "growth_3_layers", toc(stage_timer));
    PHI3 = @(x) [PHI2(x), PHI30(x)];
    predictor = @(x) PHI3(x) * Pr.Ur;

    V0 = reshape(PHI3([ ...
        zeros(numel(Pr.xx), 1), Pr.xx(:), Pr.pp(:)]) * Pr.Ur, ...
        Pr.nlf, Pr.nlf);
    figure
    hold on
    reference_x = Pr.x;
    reference_level = Pr.u0(Pr.x);
    plot(reference_x, reference_level, "r", LineWidth=1.5)
    plot_filtered_zero_contour( ...
        Pr.xx, Pr.pp, V0, reference_x, reference_level, 1.5);

    V0 = reshape(PHI3([ ...
        Pr.T * ones(numel(Pr.xx), 1), Pr.xx(:), Pr.pp(:)]) * Pr.Ur, ...
        Pr.nlf, Pr.nlf);
    figure
    hold on
    reference_x = Pr.real_x(Pr.T, Pr.x);
    reference_level = Pr.real_u(Pr.T, Pr.x);
    plot(reference_x, reference_level, "r", LineWidth=1.5)
    plot_filtered_zero_contour( ...
        Pr.xx, Pr.pp, V0, reference_x, reference_level, 1.5);

    Pr.V = PHI3([Pr.ttt(:), Pr.xxx(:), Pr.ppp(:)]) * Pr.Ur;
    plot_level_set(3, -1, Pr);
end

stage = "growth_" + string(config.stages.growth_layers) + "_layers";
Pr = record_error_plot(Pr, config, predictor, stage);
end

function [solution, diagnostics] = solve_sketched_base_system(Pr, Fb)
row_evaluator = @(indices) base_augmented_rows(Pr, Fb, indices);
[matrix, rhs, diagnostics] = build_sketched_least_squares( ...
    Pr.ni + Pr.nb, Pr.m, row_evaluator, ...
    Pr.sketching.sketched_row_count, ...
    Pr.sketching.source_rows_per_sketched_row, 1000);
solution = solve_least_squares(matrix, rhs);
end

function [matrix, rhs] = base_augmented_rows(Pr, Fb, indices)
matrix = zeros(numel(indices), Pr.m);
rhs = zeros(numel(indices), 1);

interior_positions = find(indices <= Pr.ni);
if ~isempty(interior_positions)
    source_rows = indices(interior_positions);
    matrix(interior_positions, :) = transport_matrix( ...
        Pr, Pr.pti(source_rows, :));
end

boundary_positions = find(indices > Pr.ni);
if ~isempty(boundary_positions)
    source_rows = indices(boundary_positions) - Pr.ni;
    matrix(boundary_positions, :) = -Pr.eta * Pr.atv( ...
        Pr.ptb(source_rows, :) * Pr.W + Pr.b);
    rhs(boundary_positions) = Pr.eta * Fb(source_rows);
end
end

function features = transport_matrix(Pr, points)
time = points(:, 1);
position = points(:, 2);
momentum = points(:, 3);
velocity = Pr.W(1, :) + Pr.P(momentum) .* Pr.W(2, :) - ...
    Pr.Q(time, position, momentum) .* Pr.W(3, :);
features = velocity .* Pr.diff1_atv(points * Pr.W + Pr.b);
end

function [solution, diagnostics] = solve_sketched_growth_system( ...
    Pr, Fb, GV, derivative_template, PHI20, PHI30)
include_third_layer = ~isempty(PHI30);
feature_count = size(Pr.W, 2) + size(GV.H02, 2);
if include_third_layer
    feature_count = feature_count + size(GV.H03, 2);
end
row_evaluator = @(indices) growth_augmented_rows( ...
    Pr, Fb, indices, GV, derivative_template, PHI20, PHI30);
[matrix, rhs, diagnostics] = build_sketched_least_squares( ...
    Pr.ni + Pr.nb, feature_count, row_evaluator, ...
    Pr.sketching.sketched_row_count, ...
    Pr.sketching.source_rows_per_sketched_row, 1000);
solution = solve_least_squares(matrix, rhs);
end

function [matrix, rhs] = growth_augmented_rows( ...
    Pr, Fb, indices, GV, derivative_template, PHI20, PHI30)
include_third_layer = ~isempty(PHI30);
feature_count = size(Pr.W, 2) + size(GV.H02, 2);
if include_third_layer
    feature_count = feature_count + size(GV.H03, 2);
end
matrix = zeros(numel(indices), feature_count);
rhs = zeros(numel(indices), 1);

interior_positions = find(indices <= Pr.ni);
if ~isempty(interior_positions)
    source_rows = indices(interior_positions);
    points = Pr.pti(source_rows, :);
    matrix(interior_positions, :) = growth_interior_features( ...
        points, Pr, GV, derivative_template, include_third_layer);
end

boundary_positions = find(indices > Pr.ni);
if ~isempty(boundary_positions)
    source_rows = indices(boundary_positions) - Pr.ni;
    points = Pr.ptb(source_rows, :);
    if include_third_layer
        boundary_features = [ ...
            Pr.atv(points * Pr.W + Pr.b), ...
            PHI20(points), PHI30(points)];
    else
        boundary_features = [ ...
            Pr.atv(points * Pr.W + Pr.b), PHI20(points)];
    end
    matrix(boundary_positions, :) = -Pr.eta * boundary_features;
    rhs(boundary_positions) = Pr.eta * Fb(source_rows);
end
end

function features = growth_interior_features( ...
    points, Pr, GV, derivative_template, include_third_layer)
base_features = transport_matrix(Pr, points);
[GT, current_GV] = compute_growth_derivatives( ...
    points, 1, [], GV);
[GT, current_GV] = compute_growth_derivatives( ...
    points, 2, GT, current_GV);
current_derivatives = derivative_template;
for coordinate = 1:3
    [current_derivatives, ~] = growth_derivative_part( ...
        points, GT, current_GV, current_derivatives, [], ...
        [1, 2, coordinate]);
end
time = points(:, 1);
position = points(:, 2);
momentum = points(:, 3);
second_layer_features = current_derivatives.y2.x1 + ...
    Pr.P(momentum) .* current_derivatives.y2.x2 - ...
    Pr.Q(time, position, momentum) .* current_derivatives.y2.x3;
features = [base_features, second_layer_features];

if include_third_layer
    [GT, current_GV] = compute_growth_derivatives( ...
        points, 3, GT, current_GV);
    for coordinate = 1:3
        [current_derivatives, ~] = growth_derivative_part( ...
            points, GT, current_GV, current_derivatives, [], ...
            [1, 3, coordinate]);
    end
    third_layer_features = current_derivatives.y3.x1 + ...
        Pr.P(momentum) .* current_derivatives.y3.x2 - ...
        Pr.Q(time, position, momentum) .* current_derivatives.y3.x3;
    features = [features, third_layer_features];
end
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

function [bounds, diagnostics] = select_initial_frequency(Pr)
x_axis = linspace(Pr.r_x1, Pr.r_x2, Pr.nlf);
p_axis = linspace(Pr.r_p1, Pr.r_p2, Pr.nlf);
[x, p] = ndgrid(x_axis, p_axis);
if Pr.i == 2 || Pr.i == 3
    initial_problem = Pr;
    initial_problem.ptbx = x(:);
    initial_problem.ptbp = p(:);
    target = reshape(signed_distance(initial_problem), size(p));
    for dimension = 1:2
        target = smoothdata(target, dimension, "gaussian", 5);
    end
    preprocessing = "separable_gaussian_window_5";
else
    target = p - Pr.u0(x);
    preprocessing = "none";
end
axes = {linspace(0, Pr.T, Pr.nlf), x_axis, p_axis};
[bounds, diagnostics] = select_anisotropic_frequency_bound_nd( ...
    axes, target, ...
    @(points) hyperbolic_1d_operator_coefficients(points, Pr), ...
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

function coefficients = hyperbolic_1d_operator_coefficients(points, Pr)
time = points(:, 1);
position = points(:, 2);
momentum = points(:, 3);
coefficients = [ ...
    ones(size(momentum)), ...
    Pr.P(momentum), ...
    -Pr.Q(time, position, momentum)];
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
time_spacing = Pr.T / max(Pr.nlf - 1, 1);
Pr.plot_filter.area_evaluation_bounds = Pr.D;
Pr.plot_filter.display_bounds = [ ...
    max(Pr.r_x1, Pr.D(1) - ...
        boundary_padding_grid_cells * spatial_spacing), ...
    min(Pr.r_x2, Pr.D(2) + ...
        boundary_padding_grid_cells * spatial_spacing), ...
    max(Pr.r_p1, Pr.D(3) - ...
        boundary_padding_grid_cells * level_spacing), ...
    min(Pr.r_p2, Pr.D(4) + ...
        boundary_padding_grid_cells * level_spacing), ...
    max(0, Pr.D(5) - ...
        boundary_padding_grid_cells * time_spacing), ...
    min(Pr.T, Pr.D(6) + ...
        boundary_padding_grid_cells * time_spacing)];
end
