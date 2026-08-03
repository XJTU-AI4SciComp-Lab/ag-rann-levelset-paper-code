function write_run_metadata(result_dir, config, state, wall_elapsed_seconds)
%WRITE_RUN_METADATA Save configuration, solve timing, and frequency bounds.

if ~isfolder(result_dir)
    mkdir(result_dir);
end

repo_root = "";
if isfield(config, "repo_root")
    repo_root = string(config.repo_root);
end

config_copy = config;
fields_to_remove = intersect(fieldnames(config_copy), {'repo_root', 'config_path'});
if ~isempty(fields_to_remove)
    config_copy = rmfield(config_copy, fields_to_remove);
end
if strlength(repo_root) > 0
    config_copy.output.figure_dir = portable_path( ...
        config_copy.output.figure_dir, repo_root);
    config_copy.output.result_dir = portable_path( ...
        config_copy.output.result_dir, repo_root);
end

config_file = fullfile(result_dir, "config_used.json");
file_id = fopen(config_file, "w");
if file_id < 0
    error("agrann:OutputOpenFailed", "Cannot write %s", config_file);
end
cleanup = onCleanup(@() fclose(file_id));
fprintf(file_id, "%s\n", jsonencode(config_copy, PrettyPrint=true));
clear cleanup

runtime_file = fullfile(result_dir, "runtime.txt");
file_id = fopen(runtime_file, "w");
if file_id < 0
    error("agrann:OutputOpenFailed", "Cannot write %s", runtime_file);
end
cleanup = onCleanup(@() fclose(file_id));
fprintf(file_id, "total_solve_seconds: %.9f\n", ...
    state.timing.total_solve_seconds);
fprintf(file_id, "wall_elapsed_seconds: %.9f\n", wall_elapsed_seconds);
fprintf(file_id, "maximum_normalized_manifold_error: %.12e\n", ...
    state.maximum_normalized_manifold_error);
fprintf(file_id, "maximum_normalized_manifold_error_stage: %s\n", ...
    char(state.maximum_normalized_manifold_error_stage));
for index = 1:numel(state.timing.stages)
    entry = state.timing.stages(index);
    fprintf(file_id, "stage_%s_seconds: %.9f\n", ...
        char(entry.stage), entry.seconds);
end
clear cleanup

frequency_bounds = struct;
for name = ["r1", "r2"]
    field = char(name);
    if isfield(state, field)
        frequency_bounds.(field) = state.(field);
    end
end
if isfield(state, "r")
    frequency_bounds.r_used = state.r;
end
if ~isempty(fieldnames(frequency_bounds))
    frequency_file = fullfile(result_dir, "frequency_bounds.json");
    file_id = fopen(frequency_file, "w");
    if file_id < 0
        error("agrann:OutputOpenFailed", "Cannot write %s", frequency_file);
    end
    cleanup = onCleanup(@() fclose(file_id));
    fprintf(file_id, "%s\n", ...
        jsonencode(frequency_bounds, PrettyPrint=true));
    clear cleanup
end

sketching_file = fullfile(result_dir, "sketching.json");
if isfield(state, "sketching")
    file_id = fopen(sketching_file, "w");
    if file_id < 0
        error("agrann:OutputOpenFailed", "Cannot write %s", sketching_file);
    end
    cleanup = onCleanup(@() fclose(file_id));
    fprintf(file_id, "%s\n", ...
        jsonencode(state.sketching, PrettyPrint=true));
elseif isfile(sketching_file)
    delete(sketching_file);
end
end

function value = portable_path(value, repo_root)
value = string(value);
prefix = repo_root + filesep;
if startsWith(value, prefix, IgnoreCase=ispc)
    value = extractAfter(value, strlength(prefix));
end
value = char(value);
end
