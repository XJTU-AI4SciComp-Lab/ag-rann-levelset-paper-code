function [draws, tested] = rejection_sketch(grid, coarse, seed, component)
%REJECTION_SKETCH Draw signed sketch rows directly from a virtual grid.
% Table 7 used NumPy PCG64 for proposals and signs. MATLAB evaluates the
% coarse network, tests both tubes, and assembles the accepted equations.
% The proposal block size and integer types are part of the random stream.
python = getenv("AGRANN_PYTHON");
if ~isempty(python) && pyenv().Status == "NotLoaded"
    pyenv(Version=python);
end
try
    stream = py.numpy.random.default_rng(py.list(int32([seed, grid.n, component])));
catch cause
    error("agrann:NumPyRequired", ...
        "Table 7 requires Python with NumPy. Configure pyenv or " + ...
        "set AGRANN_PYTHON before running the experiment. %s", cause.message);
end

s = coarse.sketching.sketched_row_count;
width = coarse.sketching.source_rows_per_sketched_row;
tested = 0;
block = 32768;
pool = zeros(s * width + block, 1);
accepted = 0;
ensure_available(s * width);
% NumPy fills the sketch row by row.
ids = reshape(pool(1:s*width), width, s)';
used = s * width;
for col = 2:width
    repeated = any(ids(:, col) == ids(:, 1:col-1), 2);
    while any(repeated)
        count = nnz(repeated);
        ensure_available(used + count);
        ids(repeated, col) = pool(used + (1:count));
        used = used + count;
        repeated = any(ids(:, col) == ids(:, 1:col-1), 2);
    end
end
bits = double(stream.integers(int32(0), int32(2), int32(s * width), ...
    pyargs("dtype", "int8")));
draws.indices = ids;
draws.signs = 2 * reshape(bits, width, s)' - 1;

    function ensure_available(count)
        while accepted < count
            if tested >= 1000 * block
                error("agrann:InsufficientAcceptance", ...
                    "Check tube width and the requested sketch size.");
            end
            raw = double(stream.integers(int32(0), int32(grid.count), ...
                int32(block), pyargs("dtype", "int32")));
            proposal = raw(:) + 1;
            inside = tube_membership(grid, proposal, coarse);
            next = proposal(inside(:, component));
            pool(accepted + (1:numel(next))) = next;
            accepted = accepted + numel(next);
            tested = tested + block;
        end
    end
end
