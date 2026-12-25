%RUN_ALL_CASES Reproduce the twelve Eulerian-grid runs of Table 5.
method_dir = fileparts(mfilename("fullpath"));
base = jsondecode(fileread(fullfile(method_dir, "config.json")));
base.output.show_figures = false;
base.output.save_figures = false;
base.output.close_figures = false;
grids = [32, 64, 128];
rows = zeros(4 * numel(grids), 6);
row_id = 0;
for case_id = 1:4
    for n = grids
        config = base;
        config.case_id = case_id;
        config.spatial_grid_size = n;
        config.solution_grid_size = n;
        config.momentum_grid_size = n;
        config.error_time_samples = n;
        config.output.result_dir = fullfile("results", sprintf("case%d", case_id));
        fprintf("Case %d, grid %d^3\n", case_id, n);
        result = solve_example4_eulerian_grid(config);
        row_id = row_id + 1;
        rows(row_id, :) = [case_id, n, result.grid_diagnostics.time_steps, ...
            size(result.error_reference_points, 1), result.maximum_error, ...
            result.solve_seconds];
    end
end
table5 = array2table(rows, VariableNames= ...
    ["case_id", "grid", "time_steps", "N_ref", "Err_max", "solve_seconds"]);
writetable(table5, fullfile(method_dir, "results", "table5.csv"));
disp(table5)
