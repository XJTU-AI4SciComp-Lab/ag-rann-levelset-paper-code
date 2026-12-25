function Pr = solve_hj_solution_1d(config)
%SOLVE_HJ_SOLUTION_1D Solve paper Example 4 (S and dS/dx in 1D).

if config.output.close_figures
    close all
end

validateattributes(config.case_id, {'numeric'}, ...
    {'scalar', 'integer', '>=', 1, '<=', 4});
Pr.i = config.case_id;
Pr.T = config.final_time;
Pr.activation_name = "gaussian";
Pr.zero_level_iterations = config.zero_level.iterations;
Pr.slice_grid_size = config.zero_level.slice_grid_size;
Pr.full_grid_size = config.zero_level.full_grid_size;
% The support radius is based on the original grid. Increasing the
% extraction resolution only refines the search for the common zero set.
if isfield(config.zero_level, "extraction_grid_size")
    Pr.extraction_grid_size = config.zero_level.extraction_grid_size;
end
Pr.evaluation_chunk_size = config.zero_level.evaluation_chunk_size;
T0 = config.mid_time;

rng(config.seed);

Pr = exact_solution(Pr);
Pr = apply_parameter_overrides(Pr, config.parameters);
Pr = configure_sketching(Pr, config);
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
    unifrnd(Pr.r_z1, Pr.r_z2, 1, Pr.m);
    unifrnd(Pr.r_p1, Pr.r_p2, 1, Pr.m)];
Pr.b = -sum(Pr.b .* Pr.W, 1);

Fb1 = -Pr.ptbz + Pr.u0(Pr.ptbx);
Fb2 = -Pr.ptbp + Pr.D1u0(Pr.ptbx);
[Pr.Ur, sketch_info] = solve_sketched_transport_system( ...
    Pr, Pr.pti, Pr.ptix, Pr.ptip, Pr.ptb, [Fb1, Fb2]);
Pr = record_sketching_stage(Pr, sketch_info, "normal");

Pr = record_solve_stage_time(Pr, "normal", toc(stage_timer));

number = 1;
if config.output.generate_plots
    [number, numerical_points] = plot_results(Pr, T0, number);
else
    numerical_points = joint_level_points(Pr, []);
end
Pr = record_error_plot( ...
    Pr, config, numerical_points, "normal");

if ~config.stages.adaptive
    return
end

Pr = sample_points(Pr, "zero", "unbounded");
fprintf("number of points near zero level set: %d + %d %d + %d\n", ...
    Pr.ni1, Pr.nb1, Pr.ni2, Pr.nb2);

stage_timer = tic;
Fb1 = -Pr.ptbz1 + Pr.u0(Pr.ptbx1);
Fb2 = -Pr.ptbp2 + Pr.D1u0(Pr.ptbx2);

[solution_component, sketch_info] = solve_sketched_transport_system( ...
    Pr, Pr.pti1, Pr.ptix1, Pr.ptip1, Pr.ptb1, Fb1);
Pr.Ur(:, 1) = solution_component;
Pr = record_sketching_stage( ...
    Pr, sketch_info, "adaptive_solution");
[solution_component, sketch_info] = solve_sketched_transport_system( ...
    Pr, Pr.pti2, Pr.ptix2, Pr.ptip2, Pr.ptb2, Fb2);
Pr.Ur(:, 2) = solution_component;
Pr = record_sketching_stage( ...
    Pr, sketch_info, "adaptive_gradient");

Pr = record_solve_stage_time(Pr, "adaptive", toc(stage_timer));

if config.output.generate_plots
    [~, numerical_points] = plot_results(Pr, T0, number);
else
    numerical_points = joint_level_points(Pr, []);
end
Pr = record_error_plot( ...
    Pr, config, numerical_points, "adaptive");
end

function [solution, diagnostics] = solve_sketched_transport_system( ...
    Pr, interior_points, interior_x, interior_p, ...
    boundary_points, boundary_rhs)
interior_count = size(interior_points, 1);
boundary_count = size(boundary_points, 1);
rhs_column_count = size(boundary_rhs, 2);
row_evaluator = @(indices) augmented_transport_rows( ...
    Pr, interior_points, interior_x, interior_p, ...
    boundary_points, boundary_rhs, indices);
[matrix, rhs, diagnostics] = build_sketched_least_squares( ...
    interior_count + boundary_count, Pr.m, row_evaluator, ...
    Pr.sketching.sketched_row_count, ...
    Pr.sketching.source_rows_per_sketched_row, ...
    min(1000, Pr.evaluation_chunk_size), rhs_column_count);
solution = solve_least_squares(matrix, rhs);
end

function [matrix, rhs] = augmented_transport_rows( ...
    Pr, interior_points, interior_x, interior_p, ...
    boundary_points, boundary_rhs, indices)
interior_count = size(interior_points, 1);
rhs_column_count = size(boundary_rhs, 2);
matrix = zeros(numel(indices), Pr.m);
rhs = zeros(numel(indices), rhs_column_count);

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
    rhs(boundary_positions, :) = ...
        Pr.eta * boundary_rhs(source_rows, :);
end
end

function Ai = transport_matrix(Pr, points, x, p)
features = Pr.diff1_atv(points * Pr.W + Pr.b);
if Pr.i < 4
    velocity = Pr.W(1, :) + p .* Pr.W(2, :) + ...
        p .^ 2 / 2 .* Pr.W(3, :);
else
    velocity = Pr.W(1, :) + p .* Pr.W(2, :) + ...
        (p .^ 2 / 2 - x .^ 2 / 2) .* Pr.W(3, :) - ...
        x .* Pr.W(4, :);
end
Ai = velocity .* features;
end

function [rho, diagnostics] = select_initial_frequency(Pr)
x_axis = linspace(Pr.r_x1, Pr.r_x2, Pr.nlf);
z_axis = linspace(Pr.r_z1, Pr.r_z2, Pr.nlf);
p_axis = linspace(Pr.r_p1, Pr.r_p2, Pr.nlf);
[x, z, p] = ndgrid(x_axis, z_axis, p_axis);
targets = {z - Pr.u0(x), p - Pr.D1u0(x)};
axes = { ...
    linspace(0, Pr.T, Pr.nlf), x_axis, z_axis, p_axis};
operator = @(points) hj_solution_1d_operator_coefficients( ...
    points, Pr.i);
[rho, diagnostics] = select_anisotropic_frequency_bound_nd( ...
    axes, targets, operator, "initial", "none");
end

function coefficients = hj_solution_1d_operator_coefficients( ...
    points, case_id)
x = points(:, 2);
p = points(:, 4);
if case_id < 4
    coefficients = [ ...
        ones(size(x)), p, p .^ 2 / 2, zeros(size(x))];
else
    coefficients = [ ...
        ones(size(x)), p, p .^ 2 / 2 - x .^ 2 / 2, -x];
end
end

function Pr = record_error_plot( ...
    Pr, config, numerical_points, stage)
error_config = config.error_plot;
error_config.generate_plots = config.output.generate_plots;
error_plot = analyze_spacetime_error(Pr, numerical_points, error_config, stage);
if ~isfield(Pr, "error_plots")
    Pr.error_plots = error_plot;
else
    Pr.error_plots(end + 1) = error_plot;
end
end
