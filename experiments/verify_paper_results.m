function verify_paper_results(tables)
%VERIFY_PAPER_RESULTS Check generated output at the precision in Tables 1-7.
% Run after the corresponding experiments. Examples:
%   verify_paper_results([4 5])    % AG-RaNN and Eulerian comparison
%   verify_paper_results           % every table, including the text checks
% These reference values are never read by the solvers.
if nargin == 0
    tables = 1:7;
end
validateattributes(tables, {'numeric'}, {'integer','vector','nonempty','>=',1,'<=',7});
root = fileparts(fileparts(mfilename("fullpath")));

% Table, run, T, initial equation count, N_ref, K_tube, r1, number of
% reference points, final error, number of EPS files.
runs = {
    1 "example1_case1" 1     69000 51 6 [1 1 1]     3475 4.0773e-5 15
    1 "example1_case2" 1     69000 51 6 [1 5 5]     3327 7.4629e-3 15
    1 "example1_case3" 1     69000 51 6 [1 4 8]     3215 1.6111e-2 15
    1 "example1_case4" pi    69000 51 6 [4 1 1]     2213 3.3062e-3 15
    2 "example2_case1" 1    220000 31 3 [1 1 1 1]    878 6.5959e-2 10
    2 "example2_case2" 0.5  220000 31 3 [1 3 3 4]   1116 6.1907e-2 18
    3 "example3_case1" 10    25000 51 6 [2 1 1]     1275 8.3434e-7 10
    3 "example3_case2" 10    25000 51 6 [2 1 1]     1152 2.9201e-6 10
    3 "example3_case3" 2     25000 51 6 [1 1 1]     1957 2.5249e-3 10
    3 "example3_case4" 2*pi  25000 51 6 [3 1 1]     1339 3.8880e-5 10
    4 "example4_case1" 2    105000 21 3 [5 1 1 1]    937 4.5684e-3 20
    4 "example4_case2" 2    105000 21 3 [5 1 1 1]   1683 4.5910e-3 20
    4 "example4_case3" 2    105000 21 3 [5 1 1 1]   2459 1.8114e-2 20
    4 "example4_case4" 2*pi 220000 21 3 [2 1 1 1]   1970 7.6530e-2 20
    6 "example5"       1    550000 20 3 [1 1 1 1 1] 1630 6.0264e-2 20
    7 "example5_grid51" 1   550000 51 6 [1 1 1 1 1] 1630 5.3818e-2 20
};
sketch_rows = [10000 100000 5000 5000 NaN 40000 40000];
width = [8 8 8 8 NaN 16 16];
r2 = [1 5 1; 1 1 5; 1 1 1; 1 1 1];

for i = 1:size(runs,1)
    [id, key, T, initial, grid, tube, r1, n, expected, count] = runs{i,:};
    if ~ismember(id, tables), continue, end
    folder = fullfile(root, "results", key);
    cfg = read_json(folder, "config_used.json");
    m = read_json(folder, "metrics.json");
    freq = read_json(folder, "frequency_bounds.json");
    sketch = read_json(folder, "sketching.json");
    assert(cfg.seed == 1 && cfg.final_time == T, "%s: seed or final time", key);
    assert(m.nlf == grid && m.tube_grid_cells == tube && m.reference_count == n, ...
        "%s: grid, tube or reference count", key);
    assert(isequal(freq.r1(:)', r1), "%s: first frequency bound", key);
    assert(sketch.stages(1).original_row_count == initial, "%s: initial rows", key);
    assert(all([sketch.stages.sketched_row_count] == sketch_rows(id)) && ...
        all([sketch.stages.rows_per_sketch] == width(id)), "%s: sketch size", key);
    assert(sketch.stages(1).feature_count == 2000 * (1 + (id >= 6)), ...
        "%s: first layer width", key);
    if id == 2 || id >= 6
        assert(m.time == T, "%s: expected terminal-time error", key);
    end
    stage = "adaptive";
    if id == 1
        assert(isequal(freq.r2(:)', r2(cfg.case_id,:)), "%s: growth bound", key);
        stage = "growth_2_layers";
        assert(sketch.stages(end).feature_count == 3000, "%s: growth width", key);
    elseif key == "example2_case2"
        assert(isequal(freq.r2(:)', ones(1,4)) && isequal(freq.r3(:)', ones(1,4)), ...
            "%s: growth bounds", key);
        stage = "growth_3_layers";
        assert(isequal([sketch.stages(end-1:end).feature_count], [3000 4000]), ...
            "%s: growth widths", key);
        check_value(key + " adaptive", m.errors.adaptive, 9.5300e-2);
        check_value(key + " second layer", m.errors.growth_2_layers, 6.5591e-2);
    elseif id >= 6
        check_value(key + " initial", m.errors.normal, 4.0814e-1);
        if id == 6
            check_value("condition number 1", m.condition_numbers(1), 2.4402e8);
            check_value("condition number 2", m.condition_numbers(2), 2.4539e8);
            e = m.solver_errors;
            alternatives = [e.scaled_QR, e.TSVD, e.Tikhonov];
            assert(e.QR == m.final_error && all(abs(alternatives/e.QR-1) < 0.03), ...
                "Table 6: solver comparison outside 3 percent");
        else
            assert(m.tested_candidates == 1933312, "Table 7: tested candidates");
        end
    end
    assert(string(m.final_stage) == stage && m.errors.(stage) == m.final_error, ...
        "%s: unexpected final stage", key);
    check_value(key, m.final_error, expected);
    files = fullfile(root, "figures", "generated", key, key + compose("_%02d.eps", (1:count)'));
    assert(all(isfile(files)), "%s: missing EPS output", key);
end

if ismember(5, tables)
    check_eulerian(root, cell2mat(runs(11:14,8)));
end
fprintf("Verified tables %s at the reported precision. Timings excluded.\n", mat2str(tables));
end

function data = read_json(folder, name)
file = fullfile(folder, name);
assert(isfile(file), "Missing %s. Run the corresponding experiment first.", file);
data = jsondecode(fileread(file));
end

function check_eulerian(root, counts)
file = fullfile(root, "traditional_methods", "example4_eulerian_grid", ...
    "results", "table5.csv");
assert(isfile(file), "Run the Eulerian baseline before checking Table 5.");
results = readtable(file);
assert(height(results) == 12, "Expected 12 Eulerian results.");
grids = [32 64 128];
steps = [94 190 382; 94 190 382; 62 126 254; 434 882 1778];
errors = [2.7100e-2 1.3013e-2 6.1250e-3
          5.8374e-2 3.0792e-2 1.5290e-2
          1.1488e-1 6.2388e-2 3.2647e-2
          2.7996e-1 1.8485e-1 1.0004e-1];
for k = 1:4
    for j = 1:numel(grids)
        r = results(results.case_id == k & results.grid == grids(j),:);
        label = "Eulerian case " + k + ", grid " + grids(j);
        assert(height(r) == 1 && r.time_steps == steps(k,j) && r.N_ref == counts(k), ...
            "%s: unexpected step or reference count", label);
        check_value(label, r.Err_max, errors(k,j));
    end
end
end

function check_value(label, actual, expected)
assert(isscalar(actual) && isfinite(actual) && ...
    strcmp(sprintf("%.4e", actual), sprintf("%.4e", expected)), ...
    "%s: computed %.12e, expected %.4e", label, actual, expected);
fprintf("%-32s %.4e\n", label, actual);
end
