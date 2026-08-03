%RUN_ALL_CASES Run all four Eulerian-grid baselines for paper Example 4.
method_dir = fileparts(mfilename("fullpath"));
base = jsondecode(fileread(fullfile(method_dir, "config.json")));
results = cell(4, 1);
for case_id = 3:3
    config = base;
    config.case_id = case_id;
    config.output.figure_prefix = sprintf( ...
        "example4_case%d_eulerian_grid", case_id);
    config.output.figure_dir = fullfile( ...
        "figures", "generated", sprintf("case%d", case_id));
    config.output.result_dir = fullfile( ...
        "results", sprintf("case%d", case_id));
    results{case_id} = solve_example4_eulerian_grid(config);
end
