function points = find_zero_level_set(time, Pr, grid, coarse, mask)
%FIND_ZERO_LEVEL_SET Gate adaptive roots by the local coarse-network tubes.
% On the fine grid we screen only lattice points near bracket vertices.
% The support radius is tied to the original grid, not its refinement.
radius = sqrt(Pr.T^2 + 2 * (Pr.r_x2 - Pr.r_x1)^2 + ...
    2 * (Pr.r_p2 - Pr.r_p1)^2) / (2 * Pr.zero_level_grid_size);
support = @(seeds) supported(seeds, time, radius, grid, coarse, mask);
points = joint_level_points(Pr, time, [], support);
end

function pass = supported(seeds, time, radius, grid, coarse, mask)
% Look for one interior neighbor in each component tube. The two neighbors
% need not be the same. Visit only points in the open radius-r ball.
n = grid.n;
axes = {grid.x, grid.x, grid.p, grid.p};
steps = [grid.x(2)-grid.x(1), grid.p(2)-grid.p(1)];
span = floor(radius ./ steps + 0.5);
dx = -span(1):span(1);
dp = -span(2):span(2);
[i, j, k, l] = ndgrid(dx, dx, dp, dp);
offset = [i(:), j(:), k(:), l(:)];
times = find(abs(grid.t - time) < radius)';
block = 512;
pairs = cell(ceil(size(seeds, 1) / block) * numel(times), 1);
count = 0;
for first = 1:block:size(seeds, 1)
    rows = first:min(first + block - 1, size(seeds, 1));
    X = seeds(rows, :);
    dist2 = zeros(numel(rows), size(offset, 1));
    index = zeros(size(dist2));
    for d = 1:4
        nodes = axes{d};
        nearest = round((X(:, d) - nodes(1)) / (nodes(2) - nodes(1))) + 1;
        idx = nearest + offset(:, d)';
        dist2(idx < 1 | idx > n) = inf;
        idx = min(n, max(1, idx));
        coord = reshape(nodes(idx(:)), size(idx));
        dist2 = dist2 + (X(:, d) - coord).^2;
        index = index + (idx - 1) * n^(d - 1);
    end
    for it = times
        valid = sqrt(dist2 + (grid.t(it) - time)^2) < radius;
        if any(valid(:))
            [local, ~] = find(valid);
            count = count + 1;
            pairs{count} = [local(:) + first - 1, ...
                reshape(it + n * index(valid), [], 1)];
        end
    end
end

found = false(size(seeds, 1), 2);
if count > 0
    links = vertcat(pairs{1:count});
    [ids, ~, map] = unique(links(:, 2));
    if isempty(mask)
        flags = tube_membership(grid, ids, coarse);
    else
        flags = mask(ids, :);
    end
    for component = 1:2
        found(links(flags(map, component), 1), component) = true;
    end
end
pass = all(found, 2);
end
