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

function testTerminalManifoldErrorExample2(test_case)
plots(1) = struct("stage", "normal", "times", [0 2], ...
    "maximum_errors", [0.7 0.6]);
plots(2) = struct("stage", "growth_3_layers", "times", [0 2], ...
    "maximum_errors", [0.5 0.01]);
state.error_plots = plots;
state = summarize_manifold_error("hyperbolic_2d", state);
verifyEqual(test_case, state.maximum_normalized_manifold_error, 0.01);
verifyEqual(test_case, state.maximum_normalized_manifold_error_time, 2);
verifyEqual(test_case, state.maximum_normalized_manifold_error_stage, "growth_3_layers");
verifyEqual(test_case, state.error_plots, plots);
end

function testTerminalManifoldErrorExample5AndMetadata(test_case)
% Use different component maxima so indexing the last element fails.
plot_data = struct("stage", "adaptive", "times", [0 0.75], ...
    "maximum_errors", [0.5 0.4; 0.02 0.01]);
state.error_plots = plot_data;
state = summarize_manifold_error('hj_gradient_2d', state);
verifyEqual(test_case, state.maximum_normalized_manifold_error, 0.02);
verifyEqual(test_case, state.maximum_normalized_manifold_error_time, 0.75);
verifyEqual(test_case, state.error_plots, plot_data);

folder = test_case.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
state.timing = struct("total_solve_seconds", 1, "stages", []);
write_run_metadata(folder.Folder, struct("problem", "hj_gradient_2d"), state, 2);
text = fileread(fullfile(folder.Folder, "runtime.txt"));
verifyTrue(test_case, contains(text, "maximum_normalized_manifold_error: 2.000000000000e-02"));
verifyTrue(test_case, contains(text, "maximum_normalized_manifold_error_time: 0.75"));
end

function testManifoldErrorSpacetimeUnchanged(test_case)
state.error_plots = struct("stage", "adaptive", "maximum_errors", 0.04);
state = summarize_manifold_error("hj_gradient_1d", state);
verifyEqual(test_case, state.maximum_normalized_manifold_error, 0.04);
verifyFalse(test_case, isfield(state, "maximum_normalized_manifold_error_time"));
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


function testTwoDirectionBisection(test_case)
% At x=0.17 the surface is vertical, so an isolated p-sweep misses it.
a = {0, [-1 0 1], [-1 0 1]};
phi = @(X) (X(:,2)-0.17).*(X(:,3)+0.23);
[v,meta] = sample_refined_zero_set(phi,a,4,[3 2],23);
verifyEqual(test_case,meta.grid_size,[1 5 5]);
verifyEqual(test_case,meta.brackets,[5 5]);
verifySize(test_case,v,[10 3]);
verifyLessThan(test_case,max(abs(phi(v))),1e-7);
verifyEqual(test_case,v,sample_refined_zero_set(phi,a,1000,[3 2],23));
end

function testExactVerticesAndBothSpatialAxes(test_case)
a = {1, [-1 1], [-1 1], [-1 1]};
phi = @(X) X(:,2)+X(:,3);
[v,meta] = sample_refined_zero_set(phi,a,10,[4 2 3],23);
verifyEqual(test_case,meta.grid_size,[1 3 3 3]);
verifySize(test_case,v,[9 4]);
verifyEqual(test_case,unique(v,'rows','stable'),v);
verifyEqual(test_case,phi(v),zeros(9,1));
verifyEqual(test_case,v(:,1),ones(9,1));
empty = sample_refined_zero_set(@(X) ones(size(X,1),1),a,8,[4 2 3],23);
verifySize(test_case,empty,[0 4]);
end

function testJointBisectionBothPlanesAndSupport(test_case)
% Linear graph with an analytic inverse for the second coordinate sweep.
axes4 = repmat({linspace(-1,1,11)},1,4);
bounds = repmat([-1 1],1,4);
A = [0.3601 -0.1532;0.1641 0.5256];
b = [0.072817 0.041867];
phi = @(X) X(:,3:4)-X(:,1:2)*A-b;
[v,info] = extract_joint_zero_bisection( ...
    phi,axes4,[3 4;1 2],bounds,[],23);
[a,c] = ndgrid(axes4{1},axes4{2});
fixed = [a(:) c(:)];
verifyEqual(test_case,info(1).accepted,size(fixed,1));
% More than one small rectangle may contain the same oblique intersection.
inverse = (fixed-b)/A;
inside = all(abs(inverse)<=1,2);
sweep = v(ismember(v(:,3:4),fixed,'rows'),:);
verifyEqual(test_case,unique(sweep(:,3:4),'rows'),sortrows(fixed(inside,:)));
verifyLessThan(test_case,max(abs(phi(v)),[],'all'),3e-8);
reject = @(X) false(size(X,1),1);
empty = extract_joint_zero_bisection(phi,axes4,[3 4;1 2],bounds,reject,23);
verifySize(test_case,empty,[0 4]);
end

function testExample1IndependentLevelSamples(test_case)
% A linear field p - x/2 has an exact shared zero at every reference x.
folder = fullfile(fileparts(fileparts(mfilename("fullpath"))), ...
    "src","problems","hyperbolic_1d");
old_path = path;
reset_path = onCleanup(@() path(old_path)); %#ok<NASGU>
addpath(folder,"-begin");
old_vis = get(groot,'defaultFigureVisible');
reset_vis = onCleanup(@() set(groot,'defaultFigureVisible',old_vis)); %#ok<NASGU>
set(groot,'defaultFigureVisible','off');
pr = struct('T',1,'D',[-1 1 -1 1 0 1],'i',1,'u0',@(x) x/2);
cfg = struct('time_samples',3,'spatial_samples',7,'level_samples',19, ...
    'numerical_level_samples',33,'evaluation_chunk_size',40);
phi = @(v) v(:,3)-(v(:,2)-v(:,1).*v(:,3))/2;
out = analyze_spacetime_error(pr,phi,cfg,'adaptive');
fig = gcf;
close_fig = onCleanup(@() close(fig)); %#ok<NASGU>
verifyLessThan(test_case,out.maximum_errors,1e-8);
q = findall(fig,'Type','scatter');
verifyEqual(test_case,numel(q.XData),21);
cfg.numerical_level_samples = 32;
verifyError(test_case,@() analyze_spacetime_error(pr,phi,cfg,'adaptive'), ...
    'agrann:InvalidNumericalLevelSamples');
end

function testPrescribedSketch(test_case)
A = reshape(1:18,6,3);
b = (11:16)';
draws.indices = [1 4; 2 6; 5 1];
draws.signs = [1 -1; -1 -1; -1 1];
get_rows = @(ids) select_test_rows(A, b, ids);
state = rng;
[M, v] = build_sketched_least_squares(6,3,get_rows,3,2,2,1,draws);
verifyEqual(test_case, rng, state);
S = [1 0 0 -1 0 0; 0 -1 0 0 0 -1; 1 0 0 0 -1 0] / sqrt(2);
verifyEqual(test_case, [M v], S*[A b], 'AbsTol', 1e-13);
draws.indices(1,2) = 1;
verifyError(test_case, @() build_sketched_least_squares( ...
    6,3,get_rows,3,2,2,1,draws), 'agrann:InvalidSketchDraws');
end

function testNestedRefinementDoesNotChangeTimeSamples(test_case)
axes = {0:0.5:1, -1:1, -1:0.5:1};
fn = @(x) x(:,3) - x(:,2).^2;
[pts, info] = sample_refined_zero_set(fn, axes, 37, [3 2], 23, 2);
verifyEqual(test_case, info.grid_size, [3 9 17]);
verifyEqual(test_case, unique(pts(:,1)), axes{1}');
verifyLessThan(test_case, max(abs(fn(pts))), 1e-7);
end
