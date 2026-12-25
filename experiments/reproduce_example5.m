% Table 6 uses a tensor grid. Table 7 selects sketch entries on demand.
% Both runs regenerate the same seeded initial network. The second run
% requires a Python installation with NumPy for its PCG64 random stream.
experiment_dir = fileparts(mfilename("fullpath"));
repo_root = fileparts(experiment_dir);
addpath(repo_root);
for filename = ["paper_example5.json", "paper_example5_grid51.json"]
    config = fullfile(experiment_dir, "configs", filename);
    agrann_run("hj_gradient_2d", config);
end
