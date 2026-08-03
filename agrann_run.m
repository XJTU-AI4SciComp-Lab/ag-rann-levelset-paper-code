function result = agrann_run(problem_name, config_source)
%AGRANN_RUN Public entry point for configured AG-RaNN experiments.

repo_root = fileparts(mfilename("fullpath"));
common_dir = fullfile(repo_root, "src", "common");
old_path = path;
cleanup = onCleanup(@() path(old_path));
addpath(common_dir, "-begin");
result = run_problem(problem_name, config_source);
clear cleanup
end
