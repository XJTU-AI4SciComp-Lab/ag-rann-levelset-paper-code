function Pr = solve_hj_gradient_1d(config)
%SOLVE_HJ_GRADIENT_1D Solve paper Example 3 (1D HJ gradient field).
%
% Cases and numerical sizes are selected through config instead of editing
% or commenting assignments in this solver.

if config.output.close_figures
    close all
end

validateattributes(config.case_id, {'numeric'}, ...
    {'scalar', 'integer', '>=', 1, '<=', 5});
Pr.i = config.case_id;
Pr.T = config.final_time;
Pr.activation_name = "gaussian";
if isfield(config, "evaluation_chunk_size")
    Pr.evaluation_chunk_size = config.evaluation_chunk_size;
else
    Pr.evaluation_chunk_size = config.error_plot.evaluation_chunk_size;
end
T0 = config.mid_time;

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
    unifrnd(Pr.r_p1, Pr.r_p2, 1, Pr.m)];
Pr.b = -sum(Pr.b .* Pr.W, 1);

Fb = -Pr.ptbp + Pr.u0(Pr.ptbx);
[Pr.Ur, sketch_info] = solve_sketched_transport_system( ...
    Pr, Pr.pti, Pr.ptix, Pr.ptip, Pr.ptb, Fb);
Pr = record_sketching_stage(Pr, sketch_info, "normal");
predictor = @(points) evaluate_network( ...
    points, Pr.W, Pr.b, Pr.Ur, Pr.atv, ...
    Pr.evaluation_chunk_size);

Pr = record_solve_stage_time(Pr, "normal", toc(stage_timer));

Pr = plot_solution_snapshots(Pr, T0, false);
Pr = record_error_plot(Pr, config, predictor, "normal");

if ~config.stages.adaptive
    return
end

Pr = sample_points(Pr, "zero", "unbounded");

stage_timer = tic;
Fb = -Pr.ptbp + Pr.u0(Pr.ptbx);

fprintf("number of points near zero level set: %d + %d\n", Pr.ni, Pr.nb);

[Pr.Ur, sketch_info] = solve_sketched_transport_system( ...
    Pr, Pr.pti, Pr.ptix, Pr.ptip, Pr.ptb, Fb);
Pr = record_sketching_stage(Pr, sketch_info, "adaptive");
predictor = @(points) evaluate_network( ...
    points, Pr.W, Pr.b, Pr.Ur, Pr.atv, ...
    Pr.evaluation_chunk_size);

Pr = record_solve_stage_time(Pr, "adaptive", toc(stage_timer));

Pr = plot_solution_snapshots(Pr, T0, true);
Pr = record_error_plot(Pr, config, predictor, "adaptive");
end

function [solution, diagnostics] = solve_sketched_transport_system( ...
    Pr, interior_points, interior_x, interior_p, ...
    boundary_points, boundary_rhs)
interior_count = size(interior_points, 1);
boundary_count = size(boundary_points, 1);
row_evaluator = @(indices) augmented_transport_rows( ...
    Pr, interior_points, interior_x, interior_p, ...
    boundary_points, boundary_rhs, indices);
[matrix, rhs, diagnostics] = build_sketched_least_squares( ...
    interior_count + boundary_count, Pr.m, row_evaluator, ...
    Pr.sketching.sketched_row_count, ...
    Pr.sketching.source_rows_per_sketched_row, ...
    min(1000, Pr.evaluation_chunk_size));
solution = solve_least_squares(matrix, rhs);
end

function [matrix, rhs] = augmented_transport_rows( ...
    Pr, interior_points, interior_x, interior_p, ...
    boundary_points, boundary_rhs, indices)
interior_count = size(interior_points, 1);
matrix = zeros(numel(indices), Pr.m);
rhs = zeros(numel(indices), 1);

interior_positions = find(indices <= interior_count);
if ~isempty(interior_positions)
    source_rows = indices(interior_positions);
    matrix(interior_positions, :) = transport_matrix( ...
        Pr, interior_points(source_rows, :), ...
        interior_x(source_rows), interior_p(source_rows));
end

boundary_positions = find(indices > interior_count);
if ~isempty(boundary_positions)
    source_rows = indices(boundary_positions) - interior_count;
    matrix(boundary_positions, :) = -Pr.eta * Pr.atv( ...
        boundary_points(source_rows, :) * Pr.W + Pr.b);
    rhs(boundary_positions) = Pr.eta * boundary_rhs(source_rows);
end
end

function Pr = plot_solution_snapshots(Pr, mid_time, adaptive_only)
times = [0, mid_time, Pr.T];
for index = 1:numel(times)
    time = times(index);
    query = [time * ones(numel(Pr.xx), 1), Pr.xx(:), Pr.pp(:)];
    Pr.V = reshape(evaluate_network( ...
        query, Pr.W, Pr.b, Pr.Ur, Pr.atv, ...
        Pr.evaluation_chunk_size), Pr.nlf, Pr.nlf);
    plot_level_set(2, time, Pr);
end

query = [Pr.ttt(:), Pr.xxx(:), Pr.ppp(:)];
Pr.V = evaluate_network( ...
    query, Pr.W, Pr.b, Pr.Ur, Pr.atv, ...
    Pr.evaluation_chunk_size);
if adaptive_only
    plot_level_set(3, -1, Pr);
else
    plot_level_set(3, 0, Pr);
end
end

function [rho, diagnostics] = select_initial_frequency(Pr)
x_axis = linspace(Pr.r_x1, Pr.r_x2, Pr.nlf);
p_axis = linspace(Pr.r_p1, Pr.r_p2, Pr.nlf);
[x, p] = ndgrid(x_axis, p_axis);
target = p - Pr.u0(x);
axes = {linspace(0, Pr.T, Pr.nlf), x_axis, p_axis};
operator = @(points) hj_gradient_1d_operator_coefficients(points, Pr.i);
[rho, diagnostics] = select_anisotropic_frequency_bound_nd( ...
    axes, target, operator, "initial", "none");
end

function matrix = transport_matrix(Pr, points, x, p)
if Pr.i < 4 || Pr.i == 5
    multiplier = Pr.W(1, :) + p .* Pr.W(2, :);
else
    multiplier = Pr.W(1, :) + p .* Pr.W(2, :) - ...
        x .* Pr.W(3, :);
end
matrix = multiplier .* Pr.diff1_atv(points * Pr.W + Pr.b);
end

function coefficients = hj_gradient_1d_operator_coefficients(points, case_id)
if case_id < 4 || case_id == 5
    coefficients = [ ...
        ones(size(points, 1), 1), points(:, 3), ...
        zeros(size(points, 1), 1)];
else
    coefficients = [ ...
        ones(size(points, 1), 1), points(:, 3), -points(:, 2)];
end
end

function Pr = configure_plot_filter(Pr, config)
defaults = struct("minimum_component_area_ratio", 0.50);
if isfield(config, "plot_filter")
    settings = merge_structs(defaults, config.plot_filter);
else
    settings = defaults;
end
known_fields = string(fieldnames(defaults));
unknown_fields = setdiff(string(fieldnames(settings)), known_fields);
if ~isempty(unknown_fields)
    error("agrann:UnknownPlotFilterParameter", ...
        "Unknown plot-filter parameter(s): %s", ...
        strjoin(unknown_fields, ", "));
end
validateattributes(settings.minimum_component_area_ratio, {'numeric'}, ...
    {'scalar', 'real', 'finite', '>=', 0, '<=', 1});

spacing = [ ...
    (Pr.r_x2 - Pr.r_x1) / max(Pr.nlf - 1, 1), ...
    (Pr.r_p2 - Pr.r_p1) / max(Pr.nlf - 1, 1), ...
    Pr.T / max(Pr.nlf - 1, 1)];
Pr.plot_filter = settings;
Pr.plot_filter.area_evaluation_bounds = Pr.D([3, 4, 5, 6, 1, 2]);
Pr.plot_filter.display_bounds = [ ...
    max(Pr.r_x1, Pr.D(3) - spacing(1)), ...
    min(Pr.r_x2, Pr.D(4) + spacing(1)), ...
    max(Pr.r_p1, Pr.D(5) - spacing(2)), ...
    min(Pr.r_p2, Pr.D(6) + spacing(2)), ...
    max(0, Pr.D(1) - spacing(3)), ...
    min(Pr.T, Pr.D(2) + spacing(3))];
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
