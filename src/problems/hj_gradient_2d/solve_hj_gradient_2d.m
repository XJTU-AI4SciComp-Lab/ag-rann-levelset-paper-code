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

if isfield(config.zero_level, "extraction_grid_size")
    Pr.extraction_grid_size = config.zero_level.extraction_grid_size;
end
rng(config.seed, "twister");

Pr = exact_solution(Pr);
Pr = apply_parameter_overrides(Pr, config.parameters);
Pr = configure_sketching(Pr, config);
Pr = activation(Pr);
[Pr.r1, Pr.frequency_search.r1] = ...
    select_initial_frequency(Pr);
Pr.r = Pr.r1;
Pr = sample_points(Pr);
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

rhs = [Fb1, Fb2];
rows = @(ids) initial_rows(Pr, ids, rhs);
[A, F, info] = sketch(Pr, Pr.ni + Pr.nb, rows, 2, []);
Pr.Ur = solve_least_squares(A, F);
clear A F rows
Pr = record_sketching_stage(Pr, info, "normal");
Pr = record_solve_stage_time(Pr, "normal", toc(stage_timer));

% Preserve the next sketch draws independently of figure creation.
adaptive_stream = rng;
P1 = joint_level_points(Pr, 0);
P2 = joint_level_points(Pr, Pr.T);
Pr = record_error_plot(Pr, config, [P1; P2], "normal");
if ~config.stages.adaptive
    return
end

% Table 7 refines only the adaptive grid. The coarse fit and frequency
% search above use exactly the same parameters as in Table 6.
settings = struct("reference_size", Pr.nlf, "tube_grid_cells", 3, ...
    "selection", "grid", "compare_solvers", false);
if isfield(config, "adaptive")
    settings = merge_structs(settings, config.adaptive);
end
Pr.nlf = settings.reference_size;
Pr.tube_grid_cells = settings.tube_grid_cells;
Pr = exact_solution(Pr);
grid = build_mesh(Pr);
coarse = Pr;
rng(adaptive_stream);
timer = tic;
draws = {[], []};
mask = [];
switch string(settings.selection)
    case "grid"
        mask = tube_membership(grid, (1:grid.count)', coarse);
        fprintf("Retained equations by component: %d, %d\n", sum(mask, 1));
    case "rejection"
        tested = zeros(1, 2);
        for j = 1:2
            [draws{j}, tested(j)] = rejection_sketch( ...
                grid, coarse, settings.sketch_seed, j);
        end
        Pr.tested_candidates = sum(tested);
        fprintf("Tested %d candidates in total.\n", Pr.tested_candidates);
    otherwise
        error("agrann:UnknownSelection", "Unknown adaptive selection method.");
end
Pr.timing.selection_seconds = toc(timer);

solve_seconds = 0;
variants = struct;
for j = 1:2
    timer = tic;
    if isempty(mask)
        rows = @(ids) adaptive_rows(coarse, grid, ids, j);
        count = grid.count;
    else
        retained = find(mask(:, j));
        rows = @(ids) adaptive_rows(coarse, grid, retained(ids), j);
        count = numel(retained);
    end
    [A, F, info] = sketch(coarse, count, rows, 1, draws{j});
    Pr.Ur(:, j) = solve_least_squares(A, F);
    solve_seconds = solve_seconds + toc(timer);
    Pr = record_sketching_stage(Pr, info, "adaptive_gradient_" + j);
    if settings.compare_solvers
        [Pr.condition_numbers(j), fits] = compare_sketch_solvers( ...
            A, F, settings.relative_cutoff);
        for method = string(fieldnames(fits))'
            variants.(method)(:, j) = fits.(method);
        end
        fprintf("Component %d: cond_2 = %.10g\n", j, Pr.condition_numbers(j));
    end
    clear A F
end
Pr = record_solve_stage_time(Pr, "adaptive", solve_seconds);
P3 = find_zero_level_set(0, Pr, grid, coarse, mask);
P4 = find_zero_level_set(Pr.T, Pr, grid, coarse, mask);
Pr = record_error_plot(Pr, config, [P3; P4], "adaptive");
Pr.reference_count = Pr.error_plots(end).reference_count;

if settings.compare_solvers
    Pr.solver_errors.QR = Pr.error_plots(end).maximum_errors(end, 1);
    trial = Pr;
    for method = string(fieldnames(variants))'
        trial.Ur = variants.(method);
        points = find_zero_level_set(Pr.T, trial, grid, coarse, mask);
        data = analyze_spacetime_error(trial, points, config.error_plot, method, false);
        Pr.solver_errors.(method) = data.maximum_errors(end, 1);
        fprintf("%s: final Err_max = %.10g\n", method, Pr.solver_errors.(method));
    end
end
end

function [A, F, info] = sketch(Pr, count, rows, outputs, draws)
[A, F, info] = build_sketched_least_squares(count, Pr.m, rows, ...
    Pr.sketching.sketched_row_count, ...
    Pr.sketching.source_rows_per_sketched_row, ...
    min(1000, Pr.evaluation_chunk_size), outputs, draws);
end

function [A, F] = initial_rows(Pr, ids, rhs)
is_interior = ids <= Pr.ni;
I = Pr.pti(ids(is_interior), :);
boundary = ids(~is_interior) - Pr.ni;
B = Pr.ptb(boundary, :);
[A, F] = transport_rows(Pr, is_interior, I, B, rhs(boundary, :));
end

function [A, F] = adaptive_rows(Pr, grid, ids, component)
[X, is_interior] = grid_rows(grid, ids);
B = X(~is_interior, :);
rhs = [Pr.u01(B(:, 2:3)), Pr.u02(B(:, 2:3))] - B(:, 4:5);
[A, F] = transport_rows(Pr, is_interior, X(is_interior, :), B, rhs(:, component));
end

function [A, F] = transport_rows(Pr, is_interior, I, B, rhs)
A = zeros(numel(is_interior), Pr.m);
F = zeros(numel(is_interior), size(rhs, 2));
velocity = Pr.W(1, :) + I(:, 4) .* Pr.W(2, :) + I(:, 5) .* Pr.W(3, :);
A(is_interior, :) = velocity .* Pr.diff1_atv(I * Pr.W + Pr.b);
A(~is_interior, :) = -Pr.eta * Pr.atv(B * Pr.W + Pr.b);
F(~is_interior, :) = Pr.eta * rhs;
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
