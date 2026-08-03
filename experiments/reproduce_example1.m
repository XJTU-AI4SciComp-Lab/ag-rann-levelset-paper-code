% Reproduce all four cases of paper Example 1.
experiment_dir = fileparts(mfilename("fullpath"));
repo_root = fileparts(experiment_dir);
addpath(repo_root);
base = jsondecode(fileread(fullfile(experiment_dir, "configs", "paper_example1.json")));
final_times = [1, 1, 1, pi];
for case_id = 1:4
    config = base;
    config.case_id = case_id;
    config.final_time = final_times(case_id);
    name = sprintf("example1_case%d", case_id);
    config.output.figure_prefix = name;
    config.output.figure_dir = fullfile("figures", "generated", name);
    config.output.result_dir = fullfile("results", name);
    agrann_run("hyperbolic_1d", config);
end
