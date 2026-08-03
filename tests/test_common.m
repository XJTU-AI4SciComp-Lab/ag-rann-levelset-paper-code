function tests = test_common
tests = functiontests(localfunctions);
end

function setupOnce(test_case)
repo_root = fileparts(fileparts(mfilename("fullpath")));
common_dir = fullfile(repo_root, "src", "common");
test_case.TestData.old_path = path;
addpath(common_dir, "-begin");
end

function teardownOnce(test_case)
path(test_case.TestData.old_path);
end

function testGaussianActivation(test_case)
Pr.activation_name = "gaussian";
Pr = activation(Pr);
x = [-2, -0.5, 0, 0.5, 2];
expected = exp(-x .^ 2 / 2);
verifyEqual(test_case, Pr.atv(x), expected);
verifyEqual(test_case, Pr.diff1_atv(x), -x .* expected);
verifyEqual(test_case, Pr.diff2_atv(x), (x .^ 2 - 1) .* expected);
end

function testChunkedEvaluationIsExact(test_case)
rng(7);
points = randn(31, 3);
W = randn(3, 17);
b = randn(1, 17);
coefficients = randn(17, 2);
atv = @(x) exp(-x .^ 2 / 2);
direct = atv(points * W + b) * coefficients;
chunked = evaluate_network(points, W, b, coefficients, atv, 5);
verifyEqual(test_case, chunked, direct, "AbsTol", 1e-14);
end

function testParameterOverrides(test_case)
Pr = struct("ni", 10, "m", 20, "tube", 0.5);
parameters = struct("num_interior", 12, "num_neurons", 25, "tube_width", 0.2);
Pr = apply_parameter_overrides(Pr, parameters);
verifyEqual(test_case, Pr.ni, 12);
verifyEqual(test_case, Pr.m, 25);
verifyEqual(test_case, Pr.tube, 0.2);
end

function testImplicitZeroSetSampling(test_case)
x = [0.25, 0.5, 0.75];
p = [0, 1];
predictor = @(points) points(:, 2) - points(:, 1);
points = sample_implicit_zero_set(predictor, {x, p}, 2);
verifyEqual(test_case, points, [x(:), x(:)], AbsTol=1e-15);
end

function testSparseSignedRowSketchIsReproducible(test_case)
A = reshape(1:60, 20, 3);
F = (1:20)';
evaluator = @(indices) select_test_rows(A, F, indices);

rng(19);
[A1, F1, diagnostics1] = build_sketched_least_squares( ...
    size(A, 1), size(A, 2), evaluator, 6, 4);
rng(19);
[A2, F2, diagnostics2] = build_sketched_least_squares( ...
    size(A, 1), size(A, 2), evaluator, 6, 4);
rng(19);
[A3, F3, diagnostics3] = build_sketched_least_squares( ...
    size(A, 1), size(A, 2), evaluator, 6, 4, 2);

verifyEqual(test_case, A1, A2);
verifyEqual(test_case, F1, F2);
verifyEqual(test_case, diagnostics1, diagnostics2);
verifyEqual(test_case, A1, A3);
verifyEqual(test_case, F1, F3);
verifySize(test_case, A1, [6, 3]);
verifySize(test_case, F1, [6, 1]);
verifyEqual(test_case, diagnostics1.rows_per_sketch, 4);
verifyEqual(test_case, diagnostics1.coefficient_magnitude, 0.5);
verifyEqual(test_case, diagnostics3.construction_chunk_size, 2);
end

function testSparseSignedRowSketchSupportsMultipleRightHandSides(test_case)
A = reshape(1:60, 20, 3);
F = [(1:20)', (21:40)'];
evaluator = @(indices) select_test_rows(A, F, indices);

rng(31);
[sketched_A, sketched_F, diagnostics] = ...
    build_sketched_least_squares( ...
        size(A, 1), size(A, 2), evaluator, ...
        7, 3, 2, size(F, 2));

verifySize(test_case, sketched_A, [7, 3]);
verifySize(test_case, sketched_F, [7, 2]);
verifyEqual(test_case, diagnostics.rhs_column_count, 2);
end

function testImplicitIntersectionRefinementIsChunkInvariant(test_case)
rng(41);
points = randn(11, 4);
[h1, h2, h3] = ndgrid( ...
    [-0.1, 0, 0.1], [-0.2, 0, 0.2], [-0.05, 0, 0.05]);
offsets = [zeros(27, 1), h1(:), h2(:), h3(:)]';
weights = randn(4, 9);
bias = randn(1, 9);
coefficients = randn(9, 2);
predictor = @(x) exp(-(x * weights + bias) .^ 2 / 2) * coefficients;

small_chunks = refine_implicit_intersection( ...
    points, offsets, predictor, 2, 27);
large_chunks = refine_implicit_intersection( ...
    points, offsets, predictor, 2, 100000);

verifyEqual(test_case, small_chunks, large_chunks, AbsTol=1e-14);
end

function [matrix, rhs] = select_test_rows(A, F, indices)
matrix = A(indices, :);
rhs = F(indices, :);
end

function testSmallIsosurfaceComponentsAreRemoved(test_case)
surface_mesh.vertices = [ ...
    0, 0, 0; ...
    1, 0, 0; ...
    0, 1, 0; ...
    3, 0, 0; ...
    3.1, 0, 0; ...
    3, 0.1, 0];
surface_mesh.faces = [1, 2, 3; 4, 5, 6];

[filtered, diagnostics] = filter_isosurface_components( ...
    surface_mesh, 0.15);

verifyEqual(test_case, diagnostics.component_count, 2);
verifyEqual(test_case, diagnostics.retained_component_count, 1);
verifySize(test_case, filtered.faces, [1, 3]);
verifySize(test_case, filtered.vertices, [3, 3]);
end

function testIsosurfaceAreasUseRequestedBounds(test_case)
surface_mesh.vertices = [ ...
    10, 0, 0; ...
    20, 0, 0; ...
    10, 10, 0; ...
    0, 0, 0; ...
    1, 0, 0; ...
    0, 1, 0];
surface_mesh.faces = [1, 2, 3; 4, 5, 6];
evaluation_bounds = [-1, 1, -1, 1, -1, 1];

[filtered, diagnostics] = filter_isosurface_components( ...
    surface_mesh, 0.50, evaluation_bounds);

verifyEqual(test_case, diagnostics.component_count, 1);
verifyEqual(test_case, diagnostics.retained_component_count, 1);
verifyEqual(test_case, diagnostics.area_evaluation_bounds, ...
    evaluation_bounds);
verifySize(test_case, filtered.faces, [1, 3]);
verifyEqual(test_case, sortrows(filtered.vertices), ...
    sortrows(surface_mesh.vertices(4:6, :)));
end

function testOutOfBoundsBridgeDoesNotJoinComponents(test_case)
surface_mesh.vertices = [ ...
    -1, 0, 0; ...
     0, 0, 0; ...
    -1, 1, 0; ...
     0.5, 0, 0; ...
     0.8, 0, 0; ...
     0.5, 0.2, 0; ...
     0, 10, 0];
surface_mesh.faces = [ ...
    1, 2, 3; ...
    4, 5, 6; ...
    2, 7, 4];
evaluation_bounds = [-1, 1, -1, 1, -1, 1];
display_bounds = [-1, 1, -1, 4, -1, 1];

[filtered, diagnostics] = filter_isosurface_components( ...
    surface_mesh, 0.50, evaluation_bounds, display_bounds);

verifyEqual(test_case, diagnostics.input_face_count, 3);
verifyEqual(test_case, diagnostics.in_bounds_face_count, 2);
verifyEqual(test_case, diagnostics.component_count, 2);
verifyEqual(test_case, diagnostics.retained_component_count, 1);
verifyEqual(test_case, diagnostics.ambiguous_halo_component_count, 1);
verifyEqual(test_case, diagnostics.retained_halo_face_count, 0);
verifySize(test_case, filtered.faces, [1, 3]);
verifyEqual(test_case, sortrows(filtered.vertices), ...
    sortrows(surface_mesh.vertices(1:3, :)));
end

function testUnambiguousBoundaryHaloIsRetained(test_case)
surface_mesh.vertices = [ ...
    0, 0, 0; ...
    1, 0, 0; ...
    0, 1, 0; ...
    1, 3, 0];
surface_mesh.faces = [1, 2, 3; 2, 3, 4];
evaluation_bounds = [-1, 1, -1, 1, -1, 1];
display_bounds = [-1, 1, -1, 2, -1, 1];

[filtered, diagnostics] = filter_isosurface_components( ...
    surface_mesh, 0.50, evaluation_bounds, display_bounds);

verifyEqual(test_case, diagnostics.component_count, 1);
verifyEqual(test_case, diagnostics.retained_component_count, 1);
verifyEqual(test_case, diagnostics.halo_face_count, 1);
verifyEqual(test_case, diagnostics.retained_halo_face_count, 1);
verifyEqual(test_case, diagnostics.ambiguous_halo_component_count, 0);
verifySize(test_case, filtered.faces, [2, 3]);
verifyEqual(test_case, filtered.vertices, surface_mesh.vertices);
end
