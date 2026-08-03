function tests = test_smoke_examples
tests = functiontests(localfunctions);
end

function setupOnce(test_case)
test_case.TestData.repo_root = fileparts(fileparts(mfilename("fullpath")));
test_case.TestData.old_path = path;
addpath(test_case.TestData.repo_root, "-begin");
set(groot, "defaultFigureVisible", "off");
end

function teardown(~)
close all force
end

function teardownOnce(test_case)
path(test_case.TestData.old_path);
end

function testExample1(test_case)
result = run_quick(test_case, "hyperbolic_1d", ...
    "example1_hyperbolic_1d");
verify_solve_timing(test_case, result, 3);
verifyGreaterThan(test_case, numel(result.state.Ur), 0);
verifyEqual(test_case, numel(result.state.error_plots), 3);
verifySize(test_case, result.state.r1, [1, 3]);
verifySize(test_case, result.state.r2, [1, 3]);
verifyEqual(test_case, result.state.r, result.state.r1);
verifyEqual(test_case, ...
    result.state.frequency_search.r1.components, ...
    result.state.r1);
verifyEqual(test_case, ...
    result.state.frequency_search.r2.components, ...
    result.state.r2);
verifyEqual(test_case, ...
    result.state.frequency_search.r1.target_preprocessing, "none");
verifyEqual(test_case, numel(result.state.sketching.stages), 3);
verifyEqual(test_case, ...
    result.state.plot_filter.minimum_component_area_ratio, 0.50);
verifyEqual(test_case, ...
    result.state.plot_filter.area_evaluation_bounds, result.state.D);
figures = findall(groot, Type="figure");
[~, order] = sort([figures.Number]);
figures = figures(order);
verifyEqual(test_case, numel(figures), 15);
verifyEqual(test_case, find(strcmp({figures.Tag}, "error_analysis")), ...
    [5, 10, 15]);
verifyEmpty(test_case, findall(figures(4), Type="Scatter"));
verifyEmpty(test_case, findall(figures(4), Type="ColorBar"));
end

function testExample2(test_case)
result = run_quick(test_case, "hyperbolic_2d", ...
    "example2_hyperbolic_2d");
verify_solve_timing(test_case, result, 4);
verifyGreaterThan(test_case, numel(result.state.Ur), 0);
verifyEqual(test_case, numel(result.state.error_plots), 4);
verifyEqual(test_case, ...
    string({result.state.error_plots.stage}), ...
    ["normal", "adaptive", "growth_2_layers", "growth_3_layers"]);
    verifyFalse(test_case, isfield(result.config, "data"));
error_figures = findall(groot, Type="figure", Tag="error_analysis");
verifyEqual(test_case, numel(error_figures), 8);
verifyEqual(test_case, numel(findall(groot, Type="figure")), 18);
verifySize(test_case, result.state.r1, [1, 4]);
verifySize(test_case, result.state.r2, [1, 4]);
verifyEqual(test_case, ...
    result.state.frequency_search.r1.components, ...
    result.state.r1);
verifyEqual(test_case, ...
    result.state.frequency_search.r2.components, ...
    result.state.r2);
end

function testExample3(test_case)
result = run_quick(test_case, "hj_gradient_1d", ...
    "example3_hj_gradient_1d");
verify_solve_timing(test_case, result, 2);
verifyGreaterThan(test_case, numel(result.state.Ur), 0);
verifyEqual(test_case, numel(result.state.error_plots), 2);
verifySize(test_case, result.state.r1, [1, 3]);
verifyEqual(test_case, ...
    result.state.frequency_search.r1.components, ...
    result.state.r1);
verifyEqual(test_case, numel(result.state.sketching.stages), 2);
verifyEqual(test_case, result.state.plot_filter.minimum_component_area_ratio, 0.50);
figures = findall(groot, Type="figure");
[~, order] = sort([figures.Number]);
figures = figures(order);
verifyEqual(test_case, numel(figures), 10);
verifyEqual(test_case, find(strcmp({figures.Tag}, "error_analysis")), ...
    [5, 10]);
verifyEmpty(test_case, findall(figures(4), Type="Scatter"));
verifyEmpty(test_case, findall(figures(4), Type="ColorBar"));
end

function testExample4(test_case)
result = run_quick(test_case, "hj_solution_1d", ...
    "example4_hj_solution_1d");
verify_solve_timing(test_case, result, 2);
verifyGreaterThan(test_case, numel(result.state.Ur), 0);
verifyEqual(test_case, numel(result.state.error_plots), 2);
verifySize(test_case, result.state.r1, [1, 4]);
verifyEqual(test_case, ...
    result.state.frequency_search.r1.components, ...
    result.state.r1);
verifyEqual(test_case, numel(result.state.sketching.stages), 3);
error_figures = findall(groot, Type="figure", Tag="error_analysis");
verifyEqual(test_case, numel(error_figures), 4);
end

function testExample5(test_case)
result = run_quick(test_case, "hj_gradient_2d", ...
    "example5_hj_gradient_2d");
verify_solve_timing(test_case, result, 2);
verifyGreaterThan(test_case, numel(result.state.Ur), 0);
verifyEqual(test_case, numel(result.state.error_plots), 2);
verifySize(test_case, result.state.r1, [1, 5]);
verifyEqual(test_case, ...
    result.state.frequency_search.r1.components, ...
    result.state.r1);
verifyEqual(test_case, numel(result.state.sketching.stages), 3);
verifyEqual(test_case, result.state.tube_grid_cells, 3);
error_figures = findall(groot, Type="figure", Tag="error_analysis");
verifyEqual(test_case, numel(error_figures), 8);
reference_figures = findall(groot, Type="figure", Tag="reference_solution");
verifyEqual(test_case, numel(reference_figures), 4);
numerical_figures = findall(groot, Type="figure", Tag="numerical_solution");
verifyEqual(test_case, numel(numerical_figures), 8);
figures = findall(groot, Type="figure");
[~, order] = sort([figures.Number]);
figures = figures(order);
verifyEqual(test_case, numel(figures), 20);
verifyEqual(test_case, string({figures.Tag}), ...
    [repmat("reference_solution", 1, 4), ...
     repmat(["numerical_solution", "error_analysis"], 1, 8)]);
verifyEmpty(test_case, findall(reference_figures, Type="ColorBar"));
verifyEmpty(test_case, findall(numerical_figures, Type="ColorBar"));
verifyTrue(test_case, all(arrayfun( ...
    @(figure_handle) strlength( ...
        string(figure_handle.CurrentAxes.Title.String)) == 0, ...
    [reference_figures; numerical_figures; error_figures])));
end

function result = run_quick(test_case, problem, example_name)
config_file = fullfile(test_case.TestData.repo_root, ...
    "examples", example_name, "config.json");
config = jsondecode(fileread(config_file));
config.output.show_figures = false;
config.output.save_figures = false;
config.output.save_metadata = false;
if strcmp(problem, "hyperbolic_1d")
    config.error_plot = struct( ...
        "time_samples", 9, ...
        "spatial_samples", 9, ...
        "level_samples", 17, ...
        "evaluation_chunk_size", 500);
elseif strcmp(problem, "hyperbolic_2d")
    config.error_plot = struct( ...
        "time_samples", 5, ...
        "spatial_samples", 9, ...
        "level_samples", 17, ...
        "evaluation_chunk_size", 500);
end
result = agrann_run(problem, config);
end

function verify_solve_timing(test_case, result, expected_stage_count)
verifyEqual(test_case, ...
    numel(result.state.timing.stages), expected_stage_count);
stage_total = sum([result.state.timing.stages.seconds]);
verifyEqual(test_case, ...
    result.state.timing.total_solve_seconds, stage_total, ...
    AbsTol=10 * eps(max(1, stage_total)));
verifyEqual(test_case, result.solve_seconds, stage_total, ...
    AbsTol=10 * eps(max(1, stage_total)));
verifyEqual(test_case, result.elapsed_seconds, result.solve_seconds);
verifyGreaterThanOrEqual( ...
    test_case, result.wall_elapsed_seconds, result.solve_seconds);
end
