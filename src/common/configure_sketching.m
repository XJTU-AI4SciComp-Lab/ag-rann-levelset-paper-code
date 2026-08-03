function Pr = configure_sketching(Pr, config)
%CONFIGURE_SKETCHING Validate bounded-memory row-sketch settings.

defaults = struct( ...
    "sketched_row_count", 2 * Pr.m, ...
    "source_rows_per_sketched_row", 8);
if isfield(config, "sketching")
    settings = merge_structs(defaults, config.sketching);
else
    settings = defaults;
end

known_fields = string(fieldnames(defaults));
provided_fields = string(fieldnames(settings));
unknown_fields = setdiff(provided_fields, known_fields);
if ~isempty(unknown_fields)
    error("agrann:UnknownSketchingParameter", ...
        "Unknown sketching parameter(s): %s", ...
        strjoin(unknown_fields, ", "));
end

validateattributes(settings.sketched_row_count, {'numeric'}, ...
    {'scalar', 'integer', '>=', Pr.m});
validateattributes(settings.source_rows_per_sketched_row, {'numeric'}, ...
    {'scalar', 'integer', 'positive'});
Pr.sketching = settings;
end
