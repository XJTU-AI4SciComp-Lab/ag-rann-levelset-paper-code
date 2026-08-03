% Reproduce paper Example 5.
experiment_dir = fileparts(mfilename("fullpath"));
repo_root = fileparts(experiment_dir);
addpath(repo_root);
config = fullfile(experiment_dir, "configs", "paper_example5.json");
agrann_run("hj_gradient_2d", config);
