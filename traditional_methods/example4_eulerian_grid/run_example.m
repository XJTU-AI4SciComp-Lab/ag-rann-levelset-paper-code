%RUN_EXAMPLE Run one independent Eulerian-grid baseline for paper Example 4.
method_dir = fileparts(mfilename("fullpath"));
config_file = fullfile(method_dir, "config.json");
result = solve_example4_eulerian_grid(config_file); %#ok<NASGU>
