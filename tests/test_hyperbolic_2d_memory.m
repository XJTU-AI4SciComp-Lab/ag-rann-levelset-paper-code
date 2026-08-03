function tests = test_hyperbolic_2d_memory
tests = functiontests(localfunctions);
end

function setupOnce(test_case)
repo_root = fileparts(fileparts(mfilename("fullpath")));
test_case.TestData.old_path = path;
addpath(fullfile(repo_root, "src", "common"), "-begin");
addpath(fullfile(repo_root, "src", "problems", "hyperbolic_2d"), "-begin");
end

function teardownOnce(test_case)
path(test_case.TestData.old_path);
end

function testFunctionEvaluationIsChunkInvariant(test_case)
rng(12);
points = randn(37, 4);
weights = randn(4, 9);
bias = randn(1, 9);
coefficients = randn(9, 2);
evaluator = @(x) exp(-(x * weights + bias) .^ 2 / 2) * coefficients;

direct = evaluator(points);
chunked = evaluate_function_in_chunks(evaluator, points, 5);

verifyEqual(test_case, chunked, direct, AbsTol=1e-14);
end

function testNeighborhoodRefinementIsChunkInvariant(test_case)
rng(23);
points = rand(13, 4);
[h1, h2, h3, h4] = ndgrid( ...
    [-0.1, 0, 0.1], [-0.2, 0, 0.2], ...
    [-0.15, 0, 0.15], [-0.05, 0, 0.05]);
offsets = [h1(:), h2(:), h3(:), h4(:)]';
weights = randn(4, 7);
bias = randn(1, 7);
coefficients = randn(7, 1);
predictor = @(x) exp(-(x * weights + bias) .^ 2 / 2) * coefficients;

one_center_at_a_time = refine_zero_level_points( ...
    points, offsets, 2, predictor, 81);
all_centers_at_once = refine_zero_level_points( ...
    points, offsets, 2, predictor, 100000);

verifyEqual(test_case, one_center_at_a_time, ...
    all_centers_at_once, AbsTol=1e-14);
end
