% Run every paper-scale experiment. This is computationally expensive.
experiment_dir = fileparts(mfilename("fullpath"));
run(fullfile(experiment_dir, "reproduce_example1.m"));
run(fullfile(experiment_dir, "reproduce_example2.m"));
run(fullfile(experiment_dir, "reproduce_example3.m"));
run(fullfile(experiment_dir, "reproduce_example4.m"));
run(fullfile(experiment_dir, "reproduce_example5.m"));
