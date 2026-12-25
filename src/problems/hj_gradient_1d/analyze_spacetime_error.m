function error_plot = analyze_spacetime_error( ...
    Pr, predictor, error_config, stage)
%ANALYZE_SPACETIME_ERROR Plot exact-to-numerical manifold distance.

% Use the same reduction order as the paper's zero-set evaluation.
% A near-zero network value can change sign under floating-point
% cancellation. Restore the fit thread count on return.
if isfield(error_config, "threads")
    validateattributes(error_config.threads, {'numeric'}, ...
        {'integer','scalar','positive'});
    prior = maxNumCompThreads(error_config.threads);
    cleanup = onCleanup(@() maxNumCompThreads(prior));
end
times = linspace(0, Pr.T, error_config.time_samples);
x0 = linspace(Pr.r_x1, Pr.r_x2, error_config.spatial_samples);
[time_grid, initial_grid] = ndgrid(times, x0);
exact_points = [ ...
    time_grid(:), ...
    Pr.real_x(time_grid(:), initial_grid(:)), ...
    Pr.real_u(time_grid(:), initial_grid(:))];
exact_points = restrict_to_plot_domain(exact_points, Pr);

x_axis = linspace(Pr.D(3), Pr.D(4), ...
    error_config.spatial_samples);
p_axis = linspace(Pr.D(5), Pr.D(6), ...
    error_config.level_samples);
% Refine only the numerical x and p axes. Keep the reference and time
% samples fixed, including the original restriction to the plot domain.
refinements = 1;
if isfield(error_config, "refinements")
    refinements = error_config.refinements;
end
numerical_points = sample_refined_zero_set( ...
    predictor, {times, x_axis, p_axis}, ...
    error_config.evaluation_chunk_size, [3 2], 23, refinements);
if isempty(exact_points) || isempty(numerical_points)
    error("agrann:EmptyErrorManifold", ...
        "Exact or numerical zero-set sampling returned no points.");
end

scale = [max(Pr.T, eps), ...
    Pr.D(4) - Pr.D(3), Pr.D(6) - Pr.D(5)];
[~, pointwise_error] = knnsearch( ...
    numerical_points ./ scale, exact_points ./ scale);

error_plot = struct( ...
    "stage", string(stage), ...
    "reference_count", size(exact_points, 1), ...
    "maximum_errors", max(pointwise_error));
figure(Tag="error_analysis")
scatter3( ...
    exact_points(:, 2), exact_points(:, 3), exact_points(:, 1), ...
    8, pointwise_error, "filled");
axis(Pr.D([3, 4, 5, 6, 1, 2]))
view(-38, 30)
grid on
xlabel("$x$", Interpreter="latex")
ylabel("$u$", Interpreter="latex")
zlabel("$t$", Interpreter="latex")
color_bar = colorbar;
color_bar.Label.String = ...
    "normalized distance to numerical zero level set";
end

function points = restrict_to_plot_domain(points, Pr)
keep = ...
    points(:, 2) >= Pr.D(3) & points(:, 2) <= Pr.D(4) & ...
    points(:, 3) >= Pr.D(5) & points(:, 3) <= Pr.D(6);
points = points(keep, :);
end
