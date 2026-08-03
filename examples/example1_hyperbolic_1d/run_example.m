% Minimal runnable version of paper Example 1.
example_dir = fileparts(mfilename("fullpath"));
repo_root = fileparts(fileparts(example_dir));
addpath(repo_root);
result = agrann_run("hyperbolic_1d", fullfile(example_dir, "config.json"));
