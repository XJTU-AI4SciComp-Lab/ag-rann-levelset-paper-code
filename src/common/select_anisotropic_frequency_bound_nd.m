function [bounds, diagnostics] = select_anisotropic_frequency_bound_nd( ...
    coordinate_axes, target_values, operator_coefficients, ...
    target_kind, preprocessing)
%SELECT_ANISOTROPIC_FREQUENCY_BOUND_ND Search one bound per coordinate.
%
% Each coordinate is searched independently using operator responses that
% isolate its spectral content. Spatial/level searches retain a unit time
% component so coordinates absent from the differential operator can still
% be detected through the transported feature.

if nargin < 5
    preprocessing = "none";
end
target_kind = string(target_kind);
num_coordinates = numel(coordinate_axes);
validateattributes(num_coordinates, {'numeric'}, {'scalar', '>=', 2});

switch target_kind
    case "initial"
        spatial_axes = coordinate_axes(2:end);
        if string(preprocessing) == "none"
            spectrum_strategy = "dominant";
        else
            spectrum_strategy = "energy_knee";
        end
        spatial_modes = combined_spectrum_modes( ...
            target_values, spatial_axes, spectrum_strategy);
        initial_points = tensor_points([{0}, spatial_axes]);
        coefficients = operator_coefficients(initial_points);
        half_widths = cellfun(@(axis) max( ...
            (axis(end) - axis(1)) / 2, eps), spatial_axes);
        scaled_modes = spatial_modes ./ half_widths;
        transported_frequency = abs( ...
            coefficients(:, 2:end) * scaled_modes(:)) * ...
            max((coordinate_axes{1}(end) - ...
                 coordinate_axes{1}(1)) / 2, eps);
        target_time = ceil(prctile(transported_frequency, 95));
        target_frequency = [target_time, spatial_modes];

    case "residual"
        target_frequency = combined_spectrum_modes( ...
            target_values, coordinate_axes, "dominant");

    otherwise
        error("agrann:UnknownFrequencyTarget", ...
            "Unknown frequency-search target: %s", target_kind);
end

target_frequency = max(0, target_frequency);
[search_axes, search_size] = bounded_search_axes(coordinate_axes);
search_points = tensor_points(search_axes);
coefficients = operator_coefficients(search_points);
if ~isequal(size(coefficients), ...
        [size(search_points, 1), num_coordinates])
    error("agrann:InvalidOperatorCoefficients", ...
        "Operator coefficients must have one column per coordinate.");
end

centers = cellfun(@(axis) (axis(1) + axis(end)) / 2, search_axes);
centered_points = search_points - centers;
bounds = ones(1, num_coordinates);
selected_deficits = zeros(1, num_coordinates);
evaluated_bounds_by_coordinate = cell(1, num_coordinates);
evaluated_modes_by_coordinate = cell(1, num_coordinates);
fft_evaluations_by_coordinate = zeros(1, num_coordinates);

active_dimension = 0;
cache = [];
evaluated_bounds = [];
evaluated_modes = [];

for dimension = 1:num_coordinates
    active_dimension = dimension;
    cache = containers.Map(KeyType="char", ValueType="any");
    evaluated_bounds = zeros(0, 1);
    evaluated_modes = zeros(0, 1);

    candidate = 1;
    best_deficit = inf;
    stagnant_doublings = 0;
    while true
        candidate_mode = evaluate_candidate(candidate);
        candidate_deficit = coordinate_deficit( ...
            candidate_mode, target_frequency(dimension));
        if candidate_deficit <= eps
            break
        end

        improvement_tolerance = max( ...
            1e-12, 1e-3 * max(1, best_deficit));
        if ~isfinite(best_deficit) || ...
                candidate_deficit < best_deficit - improvement_tolerance
            best_deficit = candidate_deficit;
            stagnant_doublings = 0;
        else
            stagnant_doublings = stagnant_doublings + 1;
        end
        if stagnant_doublings >= 3
            break
        end
        if candidate > flintmax / 2
            error("agrann:AnisotropicSearchOverflow", ...
                "Coordinate frequency search exceeded exact integer range.");
        end
        candidate = 2 * candidate;
    end

    lower_integer = max(1, floor(candidate / 2));
    for integer_candidate = lower_integer:candidate
        evaluate_candidate(integer_candidate);
    end

    [sorted_candidates, order] = sort(evaluated_bounds);
    sorted_modes = evaluated_modes(order);
    sorted_deficits = arrayfun( ...
        @(mode) coordinate_deficit( ...
            mode, target_frequency(dimension)), ...
        sorted_modes);
    [bounds(dimension), selected_deficits(dimension)] = ...
        select_pareto_knee(sorted_candidates, sorted_deficits);
    evaluated_bounds_by_coordinate{dimension} = sorted_candidates';
    evaluated_modes_by_coordinate{dimension} = sorted_modes';
    fft_evaluations_by_coordinate(dimension) = ...
        numel(sorted_candidates);
end

diagnostics = struct( ...
    "method", "cached_anisotropic_coordinate_spectral_knee_search_nd", ...
    "target", target_kind, ...
    "target_frequency", target_frequency, ...
    "components", bounds, ...
    "target_preprocessing", string(preprocessing), ...
    "normalized_frequency_deficit", selected_deficits, ...
    "evaluated_bounds", {evaluated_bounds_by_coordinate}, ...
    "evaluated_modes", {evaluated_modes_by_coordinate}, ...
    "fft_evaluations", sum(fft_evaluations_by_coordinate), ...
    "fft_evaluations_by_coordinate", fft_evaluations_by_coordinate, ...
    "search_grid_size", search_size);
fprintf( ...
    "automatic anisotropic %s search: target=[%s], " + ...
    "bounds=[%s], FFT evaluations=%d\n", ...
    target_kind, strtrim(sprintf("%.1f ", target_frequency)), ...
    strtrim(sprintf("%.1f ", bounds)), diagnostics.fft_evaluations);

    function mode = evaluate_candidate(candidate_bound)
        candidate_bound = max(1, round(candidate_bound));
        key = sprintf("%d", candidate_bound);
        if isKey(cache, key)
            mode = cache(key);
            return
        end

        if active_dimension == 1
            weight_vectors = zeros(1, num_coordinates);
            weight_vectors(1) = candidate_bound;
        else
            weight_vectors = zeros(2, num_coordinates);
            weight_vectors(:, 1) = 1;
            weight_vectors(:, active_dimension) = ...
                [candidate_bound; -candidate_bound];
        end

        aggregate_energy = zeros(search_size);
        for vector_index = 1:size(weight_vectors, 1)
            weights = weight_vectors(vector_index, :);
            argument = centered_points * weights';
            activation_value = exp(-argument .^ 2 / 2);
            activation_derivative = -argument .* activation_value;
            operator_multiplier = ...
                sum(coefficients .* weights, 2);
            response = activation_derivative .* operator_multiplier;
            response = response - mean(response);
            response = reshape(response, search_size);
            aggregate_energy = aggregate_energy + ...
                abs(fftn(response)) .^ 2;
        end
        modes = modes_from_energy( ...
            aggregate_energy, num_coordinates, "dominant");
        mode = modes(active_dimension);

        cache(key) = mode;
        evaluated_bounds(end + 1, 1) = candidate_bound;
        evaluated_modes(end + 1, 1) = mode;
    end
end

function deficit = coordinate_deficit(mode, target_mode)
deficit = (max(target_mode - mode, 0) / max(1, target_mode)) ^ 2;
end

function modes = combined_spectrum_modes(values, axes, strategy)
if ~iscell(values)
    values = {values};
end
array_size = cellfun(@numel, axes);
aggregate_energy = zeros(array_size);
for index = 1:numel(values)
    current = double(reshape(values{index}, array_size));
    current(~isfinite(current)) = 0;
    current = current - mean(current(:));
    aggregate_energy = aggregate_energy + abs(fftn(current)) .^ 2;
end
modes = modes_from_energy( ...
    aggregate_energy, numel(axes), strategy);
end

function modes = modes_from_energy(energy, num_dimensions, strategy)
array_size = size(energy);
array_size(end + 1:num_dimensions) = 1;
positive_index = cell(1, num_dimensions);
for dimension = 1:num_dimensions
    positive_index{dimension} = ...
        1:(floor(array_size(dimension) / 2) + 1);
end
energy = energy(positive_index{:});

modes = zeros(1, num_dimensions);
for dimension = 1:num_dimensions
    marginal = energy;
    for other = 1:num_dimensions
        if other ~= dimension
            marginal = sum(marginal, other);
        end
    end
    marginal = reshape(marginal, [], 1);
    marginal(1) = 0;
    total_energy = sum(marginal);
    if total_energy <= eps
        continue
    end
    if string(strategy) == "energy_knee"
        cumulative_energy = cumsum(marginal) / total_energy;
        normalized_frequency = linspace(0, 1, numel(marginal))';
        [~, selected] = max( ...
            cumulative_energy - normalized_frequency);
        selected = max(selected, 2);
    else
        [~, selected] = max(marginal);
    end
    modes(dimension) = selected - 1;
end
end

function points = tensor_points(axes)
num_dimensions = numel(axes);
grids = cell(1, num_dimensions);
[grids{:}] = ndgrid(axes{:});
points = zeros(numel(grids{1}), num_dimensions);
for dimension = 1:num_dimensions
    points(:, dimension) = grids{dimension}(:);
end
end

function [search_axes, search_size] = bounded_search_axes(axes)
num_dimensions = numel(axes);
axis_limit = max(5, floor(200000 ^ (1 / num_dimensions)));
search_axes = cell(size(axes));
for dimension = 1:num_dimensions
    count = min(numel(axes{dimension}), axis_limit);
    search_axes{dimension} = linspace( ...
        axes{dimension}(1), axes{dimension}(end), count);
end
search_size = cellfun(@numel, search_axes);
end

function [bound, selected_deficit] = select_pareto_knee( ...
    candidates, deficits)
best_so_far = cummin(deficits);
improvement = [true; diff(best_so_far) < -1e-12];
frontier_candidates = candidates(improvement);
frontier_deficits = best_so_far(improvement);

if isscalar(frontier_candidates)
    selected = 1;
elseif numel(frontier_candidates) == 2
    selected = 2;
else
    positive_deficits = frontier_deficits(frontier_deficits > 0);
    if isempty(positive_deficits)
        log_floor = eps;
    else
        log_floor = max(eps, min(positive_deficits) * 1e-3);
    end
    x = normalize_unit_interval(log(double(frontier_candidates)));
    y = normalize_unit_interval(log(frontier_deficits + log_floor));
    first_point = [x(1), y(1)];
    last_point = [x(end), y(end)];
    line_vector = last_point - first_point;
    denominator = max(norm(line_vector), eps);
    distances = abs( ...
        line_vector(2) * (x - first_point(1)) - ...
        line_vector(1) * (y - first_point(2))) / denominator;
    distances([1, end]) = -inf;
    [~, selected] = max(distances);
end

bound = frontier_candidates(selected);
selected_deficit = frontier_deficits(selected);
end

function normalized = normalize_unit_interval(values)
interval = max(values) - min(values);
if interval <= eps
    normalized = zeros(size(values));
else
    normalized = (values - min(values)) / interval;
end
end
