% Minimal runnable version of paper Example 5.
example_dir = fileparts(mfilename("fullpath"));
repo_root = fileparts(fileparts(example_dir));
addpath(repo_root);
result = agrann_run("hj_gradient_2d", fullfile(example_dir, "config.json"));
