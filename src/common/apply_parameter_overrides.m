function Pr = apply_parameter_overrides(Pr, parameters)
%APPLY_PARAMETER_OVERRIDES Map readable config keys to solver fields.

if nargin < 2 || isempty(parameters)
    return
end

mapping = {
    "num_interior", "ni";
    "num_boundary", "nb";
    "num_neurons", "m";
    "random_range", "r";
    "boundary_penalty", "eta";
    "plot_grid_size", "nlf";
    "tube_width", "tube";
    "adaptive_iterations", "I";
    "growth_neurons", "m2";
    "growth_random_range", "r2"
};

known = string(mapping(:, 1));
provided = string(fieldnames(parameters));
unknown = setdiff(provided, known);
if ~isempty(unknown)
    error("agrann:UnknownParameter", ...
        "Unknown parameter override(s): %s", strjoin(unknown, ", "));
end

for index = 1:size(mapping, 1)
    source = mapping{index, 1};
    target = mapping{index, 2};
    if isfield(parameters, source)
        Pr.(target) = parameters.(source);
    end
end
end
