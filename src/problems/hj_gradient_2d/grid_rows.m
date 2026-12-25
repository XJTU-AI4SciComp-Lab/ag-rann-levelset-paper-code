function [points, interior] = grid_rows(grid, ids)
%GRID_ROWS Decode equation IDs in ndgrid order, with initial data last.
n = grid.n;
ids = ids(:);
interior = ids <= grid.interior;
time = zeros(size(ids));
time(interior) = grid.t(mod(ids(interior) - 1, n) + 1);
phase = ids - grid.interior;
phase(interior) = ceil(ids(interior) / n);
[i, j, k, l] = ind2sub([n, n, n, n], phase);
points = [time, grid.x(i), grid.x(j), grid.p(k), grid.p(l)];
end
