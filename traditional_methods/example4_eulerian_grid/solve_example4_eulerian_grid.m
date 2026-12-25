function result = solve_example4_eulerian_grid(config_source)
%SOLVE_EXAMPLE4_EULERIAN_GRID Eulerian baseline for paper Example 4.

method_dir = fileparts(mfilename("fullpath"));
config = read_config(config_source);
config = resolve_config(config, method_dir);
problem = case_definition(config.case_id);

if config.output.close_figures
    close all
end
old_visibility = get(groot, "defaultFigureVisible");
visibility_cleanup = onCleanup( ...
    @() set(groot, "defaultFigureVisible", old_visibility));
if ~config.output.show_figures
    set(groot, "defaultFigureVisible", "off")
end

snapshot_times = [0, problem.mid_time, problem.final_time];
error_times = linspace(0, problem.final_time, config.error_time_samples);
target_times = unique([snapshot_times, error_times]);

wall_timer = tic;
[numerical_sets, diagnostics] = solve_level_sets( ...
    config, problem, target_times);
solve_seconds = diagnostics.setup_seconds + diagnostics.step_seconds;

reference_sets = cell(size(target_times));
for index = 1:numel(target_times)
    reference_sets{index} = reference_manifold( ...
        target_times(index), config.reference_grid_size, problem);
end

draw_plots = config.output.save_figures || config.output.show_figures;
if draw_plots
    snapshot_indices = arrayfun( ...
        @(time) find(abs(target_times - time) <= 10 * eps(max(1, time)), ...
        1, "first"), snapshot_times);
    for index = 1:numel(snapshot_indices)
        exact = reference_sets{snapshot_indices(index)};
        numerical = numerical_sets{snapshot_indices(index)};
        plot_snapshot(exact, numerical, 3, problem);
    end
    for index = 1:numel(snapshot_indices)
        exact = reference_sets{snapshot_indices(index)};
        numerical = numerical_sets{snapshot_indices(index)};
        plot_snapshot(exact, numerical, 4, problem);
    end
end

% Keep snapshot curves on the plotting grid. The error is evaluated on
% Table 4's fixed reference samples for every Eulerian resolution.
[exact_spacetime, scale, x0_range] = example4_error_reference(config.case_id);
assert(isequal(scale, [problem.final_time, diff(problem.display_x), ...
    diff(problem.display_z), diff(problem.display_p)]));
problem.error_reference_x0 = x0_range;
problem.error_reference_count = size(exact_spacetime,1);
numerical_spacetime = vertcat(numerical_sets{:});
pointwise_error = normalized_distance( ...
    exact_spacetime, numerical_spacetime, problem);
if draw_plots
    plot_spacetime(numerical_spacetime, 3, problem);
    plot_spacetime(numerical_spacetime, 4, problem);
    plot_error(exact_spacetime, pointwise_error, 3, problem);
    plot_error(exact_spacetime, pointwise_error, 4, problem);
end
maximum_error = max(pointwise_error);
wall_seconds = toc(wall_timer);

figure_files = strings(0, 1);
if config.output.save_figures
    figure_files = save_figures(config.output);
end
if config.output.save_metadata
    write_metadata(config, problem, diagnostics, ...
        solve_seconds, wall_seconds, maximum_error, method_dir);
end

fprintf("Eulerian-grid Example 4 Case %d solve time: %.6f s\n", ...
    config.case_id, solve_seconds);
fprintf("Eulerian-grid Example 4 Case %d wall time: %.6f s\n", ...
    config.case_id, wall_seconds);
fprintf("maximum normalized manifold error: %.6e\n", maximum_error);

result = struct( ...
    "method", "implicit_euler_upwind_directional_splitting", ...
    "config", config, ...
    "problem", problem, ...
    "target_times", target_times, ...
    "reference_manifolds", {reference_sets}, ...
    "error_reference_points", exact_spacetime, ...
    "error_scale", scale, ...
    "numerical_manifolds", {numerical_sets}, ...
    "pointwise_error", pointwise_error, ...
    "maximum_error", maximum_error, ...
    "maximum_normalized_manifold_error", maximum_error, ...
    "grid_diagnostics", diagnostics, ...
    "solve_seconds", solve_seconds, ...
    "wall_elapsed_seconds", wall_seconds, ...
    "figure_files", figure_files);
clear visibility_cleanup
end

function [sets, diagnostics] = solve_level_sets(config, problem, target_times)
setup_timer = tic;
nx = config.spatial_grid_size;
nz = config.solution_grid_size;
np = config.momentum_grid_size;
x = linspace(problem.computational_x(1), ...
    problem.computational_x(2), nx);
z = linspace(problem.computational_z(1), ...
    problem.computational_z(2), nz);
p = linspace(problem.computational_p(1), ...
    problem.computational_p(2), np);
dx = x(2) - x(1);
dz = z(2) - z(1);
dp = p(2) - p(1);

[X, Z, P] = ndgrid(x, z, p);
phi_solution = Z - initial_solution(X, problem.case_id);
phi_gradient = P - initial_gradient(X, problem.case_id);
fields = cat(4, phi_solution, phi_gradient);

speed_x = max(abs(p));
[xx, pp] = ndgrid(x, p);
speed_z = max(abs(0.5 .* pp .^ 2 - potential(xx, problem.case_id)), ...
    [], "all");
speed_p = max(abs(potential_gradient(x, problem.case_id)));
maximum_rate = speed_x / dx + speed_z / dz + speed_p / dp;
if maximum_rate == 0
    maximum_step = inf;
else
    maximum_step = config.cfl / maximum_rate;
end

time_interval = problem.final_time / (config.error_time_samples - 1);
steps_per_interval = max(1, ceil(time_interval / maximum_step));
dt = time_interval / steps_per_interval;
grid_size = [nx, nz, np];
speed_field_x = P;
speed_field_z = 0.5 .* P .^ 2 - potential(X, problem.case_id);
speed_field_p = -potential_gradient(X, problem.case_id);
system_x = decomposition(implicit_upwind_matrix( ...
    speed_field_x, grid_size, 1, dx, dt, false), "lu");
system_z = decomposition(implicit_upwind_matrix( ...
    speed_field_z, grid_size, 2, dz, dt, false), "lu");
system_p = decomposition(implicit_upwind_matrix( ...
    speed_field_p, grid_size, 3, dp, dt, false), "lu");

setup_seconds = toc(setup_timer);
step_seconds = 0;
sets = cell(size(target_times));
sets{1} = refined_eulerian_zero_set( ...
    fields, target_times(1), x, z, p, config, problem);
time = target_times(1);
time_steps = 0;
for target_index = 2:numel(target_times)
    step_timer = tic;
    target = target_times(target_index);
    while time < target - 10 * eps(max(1, target))
        step_size = min(dt, target - time);
        values = reshape(fields, nx * nz * np, 2);
        if abs(step_size - dt) <= 10 * eps(max(1, dt))
            values = system_x \ values;
            values = system_z \ values;
            values = system_p \ values;
        else
            final_system_x = decomposition(implicit_upwind_matrix( ...
                speed_field_x, grid_size, 1, dx, step_size, false), "lu");
            final_system_z = decomposition(implicit_upwind_matrix( ...
                speed_field_z, grid_size, 2, dz, step_size, false), "lu");
            final_system_p = decomposition(implicit_upwind_matrix( ...
                speed_field_p, grid_size, 3, dp, step_size, false), "lu");
            values = final_system_x \ values;
            values = final_system_z \ values;
            values = final_system_p \ values;
        end
        fields = reshape(values, nx, nz, np, 2);
        time = time + step_size;
        time_steps = time_steps + 1;
    end
    time = target;
    step_seconds = step_seconds + toc(step_timer);
    sets{target_index} = refined_eulerian_zero_set( ...
        fields, target, x, z, p, config, problem);
end
diagnostics = struct( ...
    "setup_seconds", setup_seconds, ...
    "step_seconds", step_seconds, ...
    "spatial_spacing", dx, ...
    "solution_spacing", dz, ...
    "momentum_spacing", dp, ...
    "time_steps", time_steps, ...
    "time_step", dt, ...
    "linear_systems_per_time_step", 3, ...
    "linear_system_dimension", nx * nz * np, ...
    "minimum_zero_point_count", min(cellfun(@(v) size(v, 1), sets)), ...
    "maximum_zero_point_count", max(cellfun(@(v) size(v, 1), sets)));
end

function matrix = implicit_upwind_matrix( ...
    speed, grid_size, dimension, spacing, time_step, periodic)
point_count = prod(grid_size);
speed = reshape(speed, [], 1);
if isscalar(speed)
    speed = repmat(speed, point_count, 1);
elseif numel(speed) ~= point_count
    speed = repmat(speed, point_count / numel(speed), 1);
end
indices = (1:point_count).';
stride = prod(grid_size(1:max(0, dimension - 1)));
coordinate = mod(floor((indices - 1) ./ stride), ...
    grid_size(dimension)) + 1;
positive = speed > 0 & (coordinate > 1 | periodic);
negative = speed < 0 & (coordinate < grid_size(dimension) | periodic);
active = positive | negative;
neighbor = indices;
neighbor(positive) = indices(positive) - stride;
neighbor(negative) = indices(negative) + stride;
if periodic
    lower_wrap = positive & coordinate == 1;
    upper_wrap = negative & coordinate == grid_size(dimension);
    neighbor(lower_wrap) = indices(lower_wrap) + ...
        stride * (grid_size(dimension) - 1);
    neighbor(upper_wrap) = indices(upper_wrap) - ...
        stride * (grid_size(dimension) - 1);
end
weight = time_step .* abs(speed) ./ spacing;
matrix = spdiags(1 + active .* weight, 0, ...
    point_count, point_count);
matrix = matrix + sparse( ...
    indices(active), neighbor(active), -weight(active), ...
    point_count, point_count);
end

function points = reference_manifold(time, count, problem)
x0 = linspace(problem.reference_x0(1), problem.reference_x0(2), count).';
switch problem.case_id
    case 1
        momentum = x0;
        position = x0 + time .* momentum;
        solution_value = 0.5 .* x0 .^ 2 + ...
            0.5 .* time .* momentum .^ 2;
    case 2
        momentum = -x0;
        position = x0 + time .* momentum;
        solution_value = -0.5 .* x0 .^ 2 + ...
            0.5 .* time .* momentum .^ 2;
    case 3
        momentum = -tanh(x0);
        position = x0 + time .* momentum;
        solution_value = -log(cosh(x0)) + ...
            0.5 .* time .* momentum .^ 2;
    case 4
        position = cos(time) .* x0 + sin(time);
        momentum = -sin(time) .* x0 + cos(time);
        solution_value = x0 + 0.25 .* (1 - x0 .^ 2) .* ...
            sin(2 .* time) + 0.5 .* x0 .* (cos(2 .* time) - 1);
end
points = [time .* ones(size(x0)), position, solution_value, momentum];
points = restrict_to_display(points, problem);
end

function points = restrict_to_display(points, problem)
if isempty(points)
    return
end
keep = points(:, 2) >= problem.display_x(1) & ...
    points(:, 2) <= problem.display_x(2) & ...
    points(:, 3) >= problem.display_z(1) & ...
    points(:, 3) <= problem.display_z(2) & ...
    points(:, 4) >= problem.display_p(1) & ...
    points(:, 4) <= problem.display_p(2);
points = points(keep, :);
end

function values = initial_solution(x, case_id)
switch case_id
    case 1
        values = 0.5 .* x .^ 2;
    case 2
        values = -0.5 .* x .^ 2;
    case 3
        values = -log(cosh(x));
    case 4
        values = x;
end
end

function values = initial_gradient(x, case_id)
switch case_id
    case 1
        values = x;
    case 2
        values = -x;
    case 3
        values = -tanh(x);
    case 4
        values = ones(size(x));
end
end

function values = potential(x, case_id)
if case_id == 4
    values = 0.5 .* x .^ 2;
else
    values = zeros(size(x));
end
end

function values = potential_gradient(x, case_id)
if case_id == 4
    values = x;
else
    values = zeros(size(x));
end
end

function plot_snapshot(reference, numerical, component, problem)
figure(Tag="numerical_solution", Color="w")
hold on
plot(reference(:, 2), reference(:, component), "r", LineWidth=1.5)
scatter(numerical(:, 2), numerical(:, component), 10, "filled")
if component == 3
    axis([problem.display_x, problem.display_z])
    ylabel("$S$", Interpreter="latex")
else
    axis([problem.display_x, problem.display_p])
    ylabel("$S_x$", Interpreter="latex")
end
xlabel("$x$", Interpreter="latex")
end

function plot_spacetime(points, component, problem)
figure(Tag="numerical_zero_manifold", Color="w")
scatter3(points(:, 2), points(:, component), points(:, 1), ...
    10, points(:, component), "filled")
if component == 3
    axis([problem.display_x, problem.display_z, 0, problem.final_time])
    ylabel("$S$", Interpreter="latex")
else
    axis([problem.display_x, problem.display_p, 0, problem.final_time])
    ylabel("$S_x$", Interpreter="latex")
end
view(3)
xlabel("$x$", Interpreter="latex")
zlabel("$t$", Interpreter="latex")
end

function distance = normalized_distance(exact, numerical, problem)
scale = [problem.final_time, diff(problem.display_x), ...
    diff(problem.display_z), diff(problem.display_p)];
scale = max(scale, eps);
[~, distance] = knnsearch(numerical ./ scale, exact ./ scale);
end

function plot_error(points, error_value, component, problem)
figure(Tag="error_analysis", Color="w")
plot_axis = axes;
scatter3(points(:, 2), points(:, component), points(:, 1), ...
    8, error_value, "filled")
if component == 3
    axis([problem.display_x, problem.display_z, 0, problem.final_time])
    ylabel("$S$", Interpreter="latex")
else
    axis([problem.display_x, problem.display_p, 0, problem.final_time])
    ylabel("$S_x$", Interpreter="latex")
end
view(3)
grid on
xlabel("$x$", Interpreter="latex")
zlabel("$t$", Interpreter="latex")
color_bar = colorbar;
color_bar.Label.String = ...
    "normalized distance to numerical common zero set";
if max(error_value) > 0
    clim(plot_axis, [0, max(error_value)])
end
end

function problem = case_definition(case_id)
validateattributes(case_id, {'numeric'}, ...
    {'scalar', 'integer', '>=', 1, '<=', 4});
problem = struct("case_id", case_id);
switch case_id
    case 1
        problem.final_time = 2;
        problem.mid_time = 1;
        problem.computational_x = [-2, 2];
        problem.computational_z = [-2.5, 2.5];
        problem.computational_p = [-2, 2];
        problem.display_x = [-1, 1];
        problem.display_z = [-1, 1];
        problem.display_p = [-1, 1];
        problem.reference_x0 = [-2, 2];
    case 2
        problem.final_time = 2;
        problem.mid_time = 1;
        problem.computational_x = [-2, 2];
        problem.computational_z = [-2.5, 2.5];
        problem.computational_p = [-2, 2];
        problem.display_x = [-1, 1];
        problem.display_z = [-1, 1];
        problem.display_p = [-1, 1];
        problem.reference_x0 = [-2, 2];
    case 3
        problem.final_time = 2;
        problem.mid_time = 1;
        problem.computational_x = [-2.5, 2.5];
        problem.computational_z = [-3, 3];
        problem.computational_p = [-1.5, 1.5];
        problem.display_x = [-1, 1];
        problem.display_z = [-1, 1];
        problem.display_p = [-1, 1];
        problem.reference_x0 = [-2.5, 2.5];
    case 4
        problem.final_time = 2 * pi;
        problem.mid_time = pi;
        problem.computational_x = [-3, 3];
        problem.computational_z = [-4, 4];
        problem.computational_p = [-3, 3];
        problem.display_x = [-2, 2];
        problem.display_z = [-2, 2];
        problem.display_p = [-2, 2];
        problem.reference_x0 = [-3, 3];
end
end

function files = save_figures(output)
if ~isfolder(output.figure_dir)
    mkdir(output.figure_dir)
end
figures = findall(groot, Type="figure");
[~, order] = sort([figures.Number]);
figures = figures(order);
files = strings(numel(figures), 1);
for index = 1:numel(figures)
    files(index) = fullfile(output.figure_dir, sprintf( ...
        "%s_%02d.%s", output.figure_prefix, index, output.figure_format));
    switch lower(string(output.figure_format))
        case "eps"
            print(figures(index), files(index), "-depsc")
        case "png"
            exportgraphics(figures(index), files(index), Resolution=300)
        case "pdf"
            exportgraphics(figures(index), files(index), ContentType="vector")
        otherwise
            error("traditional:UnsupportedFigureFormat", ...
                "Unsupported figure format: %s.", output.figure_format);
    end
end
end

function write_metadata(config, problem, diagnostics, ...
    solve_seconds, wall_seconds, maximum_error, method_dir)
if ~isfolder(config.output.result_dir)
    mkdir(config.output.result_dir)
end
config_to_save = portable_config(config, method_dir);
write_text(fullfile(config.output.result_dir, "config_used.json"), ...
    jsonencode(config_to_save, PrettyPrint=true));
runtime = sprintf([ ...
    "total_solve_seconds: %.9f\nwall_elapsed_seconds: %.9f\n" + ...
    "time_steps: %d\ntime_step: %.12e\n" + ...
    "linear_systems_per_time_step: %d\n" + ...
    "linear_system_dimension: %d\n" + ...
    "spatial_spacing: %.12e\n" + ...
    "solution_spacing: %.12e\nmomentum_spacing: %.12e\n" + ...
    "max_error: %.12e\n" + ...
    "maximum_normalized_manifold_error: %.12e\n"], ...
    solve_seconds, wall_seconds, diagnostics.time_steps, ...
    diagnostics.time_step, diagnostics.linear_systems_per_time_step, ...
    diagnostics.linear_system_dimension, ...
    diagnostics.spatial_spacing, diagnostics.solution_spacing, ...
    diagnostics.momentum_spacing, maximum_error, maximum_error);
write_text(fullfile(config.output.result_dir, "runtime.txt"), runtime);
write_text(fullfile(config.output.result_dir, "problem.json"), ...
    jsonencode(problem, PrettyPrint=true));
end

function write_text(filename, content)
file_id = fopen(filename, "w");
if file_id < 0
    error("traditional:OutputOpenFailed", "Cannot write %s.", filename);
end
cleanup = onCleanup(@() fclose(file_id));
fprintf(file_id, "%s", content);
clear cleanup
end

function config = read_config(source)
if isstruct(source)
    config = source;
else
    config = jsondecode(fileread(char(source)));
end
end

function config = resolve_config(config, method_dir)
required = [ ...
    "case_id", "spatial_grid_size", "solution_grid_size", ...
    "momentum_grid_size", "reference_grid_size", ...
    "error_time_samples", "intersection_residual_tolerance", ...
    "cfl", "output"];
missing = setdiff(required, string(fieldnames(config)));
if ~isempty(missing)
    error("traditional:MissingConfigField", ...
        "Missing configuration field(s): %s.", strjoin(missing, ", "));
end
for name = ["spatial_grid_size", "solution_grid_size", ...
        "momentum_grid_size", "reference_grid_size"]
    validateattributes(config.(name), {'numeric'}, ...
        {'scalar', 'integer', '>=', 11});
end
validateattributes(config.error_time_samples, {'numeric'}, ...
    {'scalar', 'integer', '>=', 3});
validateattributes(config.intersection_residual_tolerance, {'numeric'}, ...
    {'scalar', 'real', 'positive'});
validateattributes(config.cfl, {'numeric'}, ...
    {'scalar', 'real', 'positive', '<=', 1});
defaults = struct( ...
    "show_figures", false, "close_figures", true, ...
    "save_figures", true, "save_metadata", true, ...
    "figure_format", "eps", ...
    "figure_prefix", "example4_eulerian_grid", ...
    "figure_dir", "figures/generated", "result_dir", "results");
names = fieldnames(config.output);
for index = 1:numel(names)
    defaults.(names{index}) = config.output.(names{index});
end
config.output = defaults;
config.output.figure_dir = resolve_path( ...
    method_dir, config.output.figure_dir);
config.output.result_dir = resolve_path( ...
    method_dir, config.output.result_dir);
grid_subdirectory = sprintf( ...
    "grid_x%d_z%d_p%d", ...
    config.spatial_grid_size, config.solution_grid_size, ...
    config.momentum_grid_size);
config.output.figure_dir = append_subdirectory_once( ...
    config.output.figure_dir, grid_subdirectory);
config.output.result_dir = append_subdirectory_once( ...
    config.output.result_dir, grid_subdirectory);
end

function value = resolve_path(method_dir, value)
value = char(value);
if isempty(regexp(value, '^[A-Za-z]:[\\/]', 'once')) && ...
        ~startsWith(value, filesep)
    value = fullfile(method_dir, value);
end
end

function config = portable_config(config, method_dir)
prefix = string(method_dir) + filesep;
for name = ["figure_dir", "result_dir"]
    value = string(config.output.(name));
    if startsWith(value, prefix, IgnoreCase=ispc)
        value = extractAfter(value, strlength(prefix));
    end
    config.output.(name) = char(value);
end
end

function value = append_subdirectory_once(value, subdirectory)
[~, leaf] = fileparts(value);
if ~strcmpi(leaf, subdirectory)
    value = fullfile(value, subdirectory);
end
end
