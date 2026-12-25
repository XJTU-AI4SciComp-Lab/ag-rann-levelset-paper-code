function state = summarize_manifold_error(problem_name, state)
%SUMMARIZE_MANIFOLD_ERROR Report the final stage and retain all plot data.

if ~isfield(state, "error_plots") || isempty(state.error_plots)
    error("agrann:MissingManifoldError", ...
        "The solver did not record normalized manifold-error data.");
end
final_error = state.error_plots(end);
if ~isfield(final_error, "maximum_errors") || isempty(final_error.maximum_errors)
    error("agrann:MissingManifoldError", ...
        "The final error-analysis stage did not record a maximum error.");
end

values = final_error.maximum_errors;
switch string(problem_name)
    case "hyperbolic_2d"
        % Example 2 stores one row with one entry per snapshot.
        values = values(end);
        state.maximum_normalized_manifold_error_time = final_error.times(end);
    case "hj_gradient_2d"
        % Example 5 stores times by row and components by column.
        values = values(end, :);
        state.maximum_normalized_manifold_error_time = final_error.times(end);
end
state.maximum_normalized_manifold_error = max(values, [], "all");
state.maximum_normalized_manifold_error_stage = string(final_error.stage);
end
