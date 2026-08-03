% Run unit, smoke, and legacy-output regression tests.
test_dir = fileparts(mfilename("fullpath"));
repo_root = fileparts(test_dir);
addpath(repo_root);
results = runtests(test_dir, IncludeSubfolders=true);
assertSuccess(results);
