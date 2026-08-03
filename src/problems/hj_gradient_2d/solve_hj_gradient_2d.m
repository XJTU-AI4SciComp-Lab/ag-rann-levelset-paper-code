function Pr = solve_hj_gradient_2d(config)
%SOLVE_HJ_GRADIENT_2D Solve paper Example 5 (2D HJ gradient field).

if config.output.close_figures
    close all
end

Pr.ni = 500000;
Pr.nb = 50000;
Pr.m = 4000;
Pr.eta = 15;
Pr.nlf = 20;
Pr.T = config.final_time;
Pr.activation_name = "gaussian";
Pr.zero_level_grid_size = config.zero_level.grid_size;
Pr.zero_level_iterations = config.zero_level.iterations;
Pr.evaluation_chunk_size = config.zero_level.evaluation_chunk_size;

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
plot_reference_snapshots(Pr, config.error_plot);

stage_timer = tic;

Pr.W = sample_anisotropic_weights(Pr.r, Pr.m);
Pr.b = [ ...
    unifrnd(0, Pr.T, 1, Pr.m);
    unifrnd(Pr.r_x1, Pr.r_x2, 1, Pr.m);
    unifrnd(Pr.r_x1, Pr.r_x2, 1, Pr.m);
    unifrnd(Pr.r_p1, Pr.r_p2, 1, Pr.m);
    unifrnd(Pr.r_p1, Pr.r_p2, 1, Pr.m)];
Pr.b = -sum(Pr.b .* Pr.W, 1);

Fb1 = -Pr.ptbp(:, 1) + Pr.u01(Pr.ptbx);
Fb2 = -Pr.ptbp(:, 2) + Pr.u02(Pr.ptbx);

[Pr.Ur, sketch_info] = solve_sketched_transport_system( ...
    Pr, Pr.pti, Pr.ptip, Pr.ptb, [Fb1, Fb2]);
Pr = record_sketching_stage(Pr, sketch_info, "normal");

Pr = record_solve_stage_time(Pr, "normal", toc(stage_timer));

P1 = find_zero_level_set(0, Pr, Pr.zero_level_iterations);
P2 = find_zero_level_set(Pr.T, Pr, Pr.zero_level_iterations);
Pr = record_error_plot( ...
    Pr, config, [P1; P2], "normal");

if ~config.stages.adaptive
    return
end

query = [ ...
    Pr.ttttt(:), Pr.xxxxx1(:), Pr.xxxxx2(:), ...
    Pr.ppppp1(:), Pr.ppppp2(:)];
Pr.V = evaluate_network(query, Pr.W, Pr.b, Pr.Ur, ...
    Pr.atv, Pr.evaluation_chunk_size);
Pr = sample_points(Pr, "zero", "unbounded");
fprintf("number of points near zero level set: %d + %d %d + %d\n", ...
    Pr.ni1, Pr.nb1, Pr.ni2, Pr.nb2);

stage_timer = tic;
Fb1 = -Pr.ptbp1(:, 1) + Pr.u01(Pr.ptbx1);
Fb2 = -Pr.ptbp2(:, 2) + Pr.u02(Pr.ptbx2);

[solution_component, sketch_info] = solve_sketched_transport_system( ...
    Pr, Pr.pti1, Pr.ptip1, Pr.ptb1, Fb1);
Pr.Ur(:, 1) = solution_component;
Pr = record_sketching_stage( ...
    Pr, sketch_info, "adaptive_gradient_1");
[solution_component, sketch_info] = solve_sketched_transport_system( ...
    Pr, Pr.pti2, Pr.ptip2, Pr.ptb2, Fb2);
Pr.Ur(:, 2) = solution_component;
Pr = record_sketching_stage( ...
    Pr, sketch_info, "adaptive_gradient_2");

Pr = record_solve_stage_time(Pr, "adaptive", toc(stage_timer));

P3 = find_zero_level_set(0, Pr, Pr.zero_level_iterations);
P4 = find_zero_level_set(Pr.T, Pr, Pr.zero_level_iterations);
Pr = record_error_plot( ...
    Pr, config, [P3; P4], "adaptive");
end

function Ai = transport_matrix(Pr, points, momentum)
velocity = Pr.W(1, :) + momentum(:, 1) .* Pr.W(2, :) + ...
    momentum(:, 2) .* Pr.W(3, :);
Ai = velocity .* Pr.diff1_atv(points * Pr.W + Pr.b);
end

function [solution, diagnostics] = solve_sketched_transport_system( ...
    Pr, interior_points, interior_momentum, ...
    boundary_points, boundary_rhs)
interior_count = size(interior_points, 1);
boundary_count = size(boundary_points, 1);
rhs_column_count = size(boundary_rhs, 2);
row_evaluator = @(indices) augmented_transport_rows( ...
    Pr, interior_points, interior_momentum, ...
    boundary_points, boundary_rhs, indices);
[matrix, rhs, diagnostics] = build_sketched_least_squares( ...
    interior_count + boundary_count, Pr.m, row_evaluator, ...
    Pr.sketching.sketched_row_count, ...
    Pr.sketching.source_rows_per_sketched_row, ...
    min(1000, Pr.evaluation_chunk_size), rhs_column_count);
solution = solve_least_squares(matrix, rhs);
end

function [matrix, rhs] = augmented_transport_rows( ...
    Pr, interior_points, interior_momentum, ...
    boundary_points, boundary_rhs, indices)
interior_count = size(interior_points, 1);
rhs_column_count = size(boundary_rhs, 2);
matrix = zeros(numel(indices), Pr.m);
rhs = zeros(numel(indices), rhs_column_count);
chunk_size = min(1000, Pr.evaluation_chunk_size);

interior_positions = find(indices <= interior_count);
for first = 1:chunk_size:numel(interior_positions)
    last = min(first + chunk_size - 1, numel(interior_positions));
    positions = interior_positions(first:last);
    source_rows = indices(positions);
    matrix(positions, :) = transport_matrix( ...
        Pr, interior_points(source_rows, :), ...
        interior_momentum(source_rows, :));
end

boundary_positions = find(indices > interior_count);
for first = 1:chunk_size:numel(boundary_positions)
    last = min(first + chunk_size - 1, numel(boundary_positions));
    positions = boundary_positions(first:last);
    source_rows = indices(positions) - interior_count;
    matrix(positions, :) = -Pr.eta * Pr.atv( ...
        boundary_points(source_rows, :) * Pr.W + Pr.b);
    rhs(positions, :) = Pr.eta * boundary_rhs(source_rows, :);
end
end

function plot_reference_snapshots(Pr, error_config)
x0_axis = linspace( ...
    Pr.r_x1, Pr.r_x2, error_config.spatial_samples);
[x01, x02] = ndgrid(x0_axis, x0_axis);
initial_position = [x01(:), x02(:)];
initial_momentum = [ ...
    Pr.u01(initial_position), Pr.u02(initial_position)];

times = [0, Pr.T];
for time = times
    position = initial_position + initial_momentum * time;
    points = [ ...
        time * ones(size(position, 1), 1), ...
        position, initial_momentum];
    points = restrict_reference_to_plot_domain(points, Pr);
    plot_reference_component( ...
        points, 4, Pr.D([3, 4, 5, 6, 7, 8]));
    plot_reference_component( ...
        points, 5, Pr.D([3, 4, 5, 6, 9, 10]));
end
end

function points = restrict_reference_to_plot_domain(points, Pr)
keep = ...
    points(:, 2) >= Pr.D(3) & points(:, 2) <= Pr.D(4) & ...
    points(:, 3) >= Pr.D(5) & points(:, 3) <= Pr.D(6) & ...
    points(:, 4) >= Pr.D(7) & points(:, 4) <= Pr.D(8) & ...
    points(:, 5) >= Pr.D(9) & points(:, 5) <= Pr.D(10);
points = points(keep, :);
end

function plot_reference_component(points, component, limits)
figure(Tag="reference_solution")
scatter3( ...
    points(:, 2), points(:, 3), points(:, component), ...
    10, points(:, component), "filled")
axis(limits)
view(3)
end

function [rho, diagnostics] = select_initial_frequency(Pr)
x_axis = linspace(Pr.r_x1, Pr.r_x2, Pr.nlf);
p_axis = linspace(Pr.r_p1, Pr.r_p2, Pr.nlf);
[x1, x2, p1, p2] = ndgrid(x_axis, x_axis, p_axis, p_axis);
space = [x1(:), x2(:)];
target1 = p1 - reshape(Pr.u01(space), size(p1));
target2 = p2 - reshape(Pr.u02(space), size(p2));
axes = { ...
    linspace(0, Pr.T, Pr.nlf), ...
    x_axis, x_axis, p_axis, p_axis};
[rho, diagnostics] = select_anisotropic_frequency_bound_nd( ...
    axes, {target1, target2}, ...
    @hj_gradient_2d_operator_coefficients, "initial", "none");
end

function coefficients = hj_gradient_2d_operator_coefficients(points)
coefficients = [ ...
    ones(size(points, 1), 1), ...
    points(:, 4), points(:, 5), ...
    zeros(size(points, 1), 2)];
end

function Pr = record_error_plot( ...
    Pr, config, numerical_points, stage)
error_plot = analyze_spacetime_error( ...
    Pr, numerical_points, config.error_plot, stage);
if ~isfield(Pr, "error_plots")
    Pr.error_plots = error_plot;
else
    Pr.error_plots(end + 1) = error_plot;
end
end
