function tests = test_regression_outputs
tests = functiontests(localfunctions);
end

function setupOnce(test_case)
test_case.TestData.repo_root = fileparts(fileparts(mfilename("fullpath")));
test_case.TestData.old_path = path;
addpath(test_case.TestData.repo_root, "-begin");
addpath(fileparts(mfilename("fullpath")), "-begin");
set(groot, "defaultFigureVisible", "off");
end

function teardown(test_case)
close all force
end

function teardownOnce(test_case)
path(test_case.TestData.old_path);
end

function testExample1CurrentOutputIsDeterministic(test_case)
run_determinism(test_case, "hyperbolic_1d", ...
    "example1_hyperbolic_1d");
end

function testExample3CurrentOutputIsDeterministic(test_case)
run_determinism(test_case, "hj_gradient_1d", ...
    "example3_hj_gradient_1d");
end

function run_determinism(test_case, problem, example_name)
config_file = fullfile(test_case.TestData.repo_root, ...
    "examples", example_name, "config.json");
config = jsondecode(fileread(config_file));
config.output.show_figures = false;
config.output.save_figures = false;
config.output.save_metadata = false;

agrann_run(problem, config);
first = graphics_signature;
close all force
agrann_run(problem, config);
second = graphics_signature;
verifyEqual(test_case, first, second);
end
