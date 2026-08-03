function result = run_problem(problem_name, config_source)
%RUN_PROBLEM Run one configured paper experiment with isolated MATLAB paths.

common_dir = fileparts(mfilename("fullpath"));
src_dir = fileparts(common_dir);
repo_root = fileparts(src_dir);
problem_dir = fullfile(src_dir, "problems", problem_name);
if ~isfolder(problem_dir)
    error("agrann:UnknownProblem", "Unknown problem directory: %s", problem_name);
end

config = read_config(config_source);
config.repo_root = repo_root;
config.problem = problem_name;
config = normalize_output_config(config, repo_root);

old_path = path;
path_cleanup = onCleanup(@() path(old_path));
addpath(common_dir, "-begin");
addpath(problem_dir, "-begin");

old_visibility = get(groot, "defaultFigureVisible");
visibility_cleanup = onCleanup(@() set(groot, "defaultFigureVisible", old_visibility));
if ~config.output.show_figures
    set(groot, "defaultFigureVisible", "off");
end

solver_name = solver_for_problem(problem_name);
run_timer = tic;
Pr = feval(solver_name, config);
wall_elapsed_seconds = toc(run_timer);
if ~isfield(Pr, "timing") || ...
        ~isfield(Pr.timing, "total_solve_seconds")
    error("agrann:MissingSolveTiming", ...
        "Solver %s did not record plot-free solve timing.", solver_name);
end
solve_seconds = Pr.timing.total_solve_seconds;
[maximum_error, maximum_error_stage] = ...
    final_maximum_normalized_manifold_error(Pr);
Pr.maximum_normalized_manifold_error = maximum_error;
Pr.maximum_normalized_manifold_error_stage = maximum_error_stage;

figure_files = strings(0, 1);
if config.output.save_figures
    figure_files = save_all_figures( ...
        config.output.figure_dir, config.output.figure_prefix, ...
        config.output.figure_format);
end
if config.output.save_metadata
    write_run_metadata( ...
        config.output.result_dir, config, Pr, wall_elapsed_seconds);
end

result = struct( ...
    "problem", problem_name, ...
    "config", config, ...
    "state", Pr, ...
    "elapsed_seconds", solve_seconds, ...
    "solve_seconds", solve_seconds, ...
    "wall_elapsed_seconds", wall_elapsed_seconds, ...
    "maximum_normalized_manifold_error", maximum_error, ...
    "maximum_normalized_manifold_error_stage", maximum_error_stage, ...
    "figure_files", figure_files);

clear visibility_cleanup path_cleanup
end

function [maximum_error, stage] = ...
    final_maximum_normalized_manifold_error(state)
if ~isfield(state, "error_plots") || isempty(state.error_plots)
    error("agrann:MissingManifoldError", ...
        "The solver did not record normalized manifold-error data.");
end
final_error = state.error_plots(end);
if ~isfield(final_error, "maximum_errors") || ...
        isempty(final_error.maximum_errors)
    error("agrann:MissingManifoldError", ...
        "The final error-analysis stage did not record a maximum error.");
end
maximum_error = max(final_error.maximum_errors, [], "all");
stage = string(final_error.stage);
end

function config = normalize_output_config(config, repo_root)
defaults = struct;
defaults.show_figures = true;
defaults.close_figures = true;
defaults.save_figures = false;
defaults.save_metadata = false;
defaults.figure_format = "eps";
defaults.figure_prefix = string(config.problem);
defaults.figure_dir = fullfile("figures", "generated", config.problem);
defaults.result_dir = fullfile("results", config.problem);

if ~isfield(config, "output")
    config.output = defaults;
else
    config.output = merge_structs(defaults, config.output);
end
config.output.figure_dir = resolve_repo_path(repo_root, config.output.figure_dir);
config.output.result_dir = resolve_repo_path(repo_root, config.output.result_dir);

error_plot_defaults = struct;
error_plot_defaults.time_samples = 11;
error_plot_defaults.spatial_samples = 21;
error_plot_defaults.level_samples = 41;
error_plot_defaults.evaluation_chunk_size = 5000;
if ~isfield(config, "error_plot")
    config.error_plot = error_plot_defaults;
else
    config.error_plot = merge_structs( ...
        error_plot_defaults, config.error_plot);
end
end

function resolved = resolve_repo_path(repo_root, candidate)
candidate = char(candidate);
if is_absolute_path(candidate)
    resolved = candidate;
else
    resolved = fullfile(repo_root, candidate);
end
end

function tf = is_absolute_path(candidate)
tf = ~isempty(regexp(candidate, "^[A-Za-z]:[\\/]", "once")) || ...
    startsWith(candidate, filesep);
end

function solver_name = solver_for_problem(problem_name)
switch problem_name
    case "hyperbolic_1d"
        solver_name = "solve_hyperbolic_1d";
    case "hyperbolic_2d"
        solver_name = "solve_hyperbolic_2d";
    case "hj_gradient_1d"
        solver_name = "solve_hj_gradient_1d";
    case "hj_solution_1d"
        solver_name = "solve_hj_solution_1d";
    case "hj_gradient_2d"
        solver_name = "solve_hj_gradient_2d";
    otherwise
        error("agrann:UnknownProblem", "Unknown problem: %s", problem_name);
end
end
