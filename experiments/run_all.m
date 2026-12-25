% Recompute Tables 1-7, all case figures and both method illustrations.
suite_dir = fileparts(mfilename("fullpath"));
addpath(suite_dir, fullfile(suite_dir, "method_figures"));
reproduce_collocation_figure();
reproduce_zero_level_refinement();
for example_id = 1:5
    run(fullfile(suite_dir, sprintf("reproduce_example%d.m", example_id)));
end
run(fullfile(fileparts(suite_dir), "traditional_methods", ...
    "example4_eulerian_grid", "run_all_cases.m"));
verify_paper_results();
