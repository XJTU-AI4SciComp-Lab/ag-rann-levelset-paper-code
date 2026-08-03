function values = evaluate_function_in_chunks( ...
    evaluator, points, chunk_size)
%EVALUATE_FUNCTION_IN_CHUNKS Evaluate a row-wise function with bounded memory.

validateattributes(evaluator, {'function_handle'}, {'scalar'});
if isempty(points)
    values = zeros(0, 1, "like", points);
    return
end
if nargin < 3 || isempty(chunk_size) || ~isfinite(chunk_size)
    chunk_size = size(points, 1);
end
chunk_size = max(1, floor(chunk_size));

first_last = min(chunk_size, size(points, 1));
first_values = evaluator(points(1:first_last, :));
if size(first_values, 1) ~= first_last
    error("agrann:InvalidChunkedFunctionRows", ...
        "The evaluator must return one output row per input row.");
end
values = zeros( ...
    size(points, 1), size(first_values, 2), "like", first_values);
values(1:first_last, :) = first_values;

for first = first_last + 1:chunk_size:size(points, 1)
    last = min(first + chunk_size - 1, size(points, 1));
    rows = first:last;
    current_values = evaluator(points(rows, :));
    if ~isequal(size(current_values), [numel(rows), size(values, 2)])
        error("agrann:InvalidChunkedFunctionSize", ...
            "The evaluator returned inconsistent output dimensions.");
    end
    values(rows, :) = current_values;
end
end
