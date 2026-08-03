% Minimal runnable version of paper Example 2.
example_dir = fileparts(mfilename("fullpath"));
repo_root = fileparts(fileparts(example_dir));
addpath(repo_root);
result = agrann_run("hyperbolic_2d", fullfile(example_dir, "config.json"));
