% Reproduce both cases of paper Example 2.
run_cases();

function run_cases()
% Preserve the thread count used for the paper's least-squares solves.
previous_threads = maxNumCompThreads(8);
restore_threads = onCleanup(@() maxNumCompThreads(previous_threads));
experiment_dir = fileparts(mfilename("fullpath"));
repo_root = fileparts(experiment_dir);
addpath(repo_root);
base = jsondecode(fileread(fullfile(experiment_dir, "configs", "paper_example2.json")));
final_times = [1, 0.5];
for case_id = 1:numel(final_times)
    config = base;
    config.case_id = case_id;
    config.final_time = final_times(case_id);
    name = sprintf("example2_case%d", case_id);
    config.output.figure_prefix = name;
    config.output.figure_dir = fullfile("figures", "generated", name);
    config.output.result_dir = fullfile("results", name);
    result = agrann_run("hyperbolic_2d", config);
    fprintf("%s: maximum error at t=%g is %.12e\n", name, ...
        config.final_time, result.maximum_normalized_manifold_error);
    clear result
end
end
