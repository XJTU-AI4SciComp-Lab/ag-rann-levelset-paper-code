function [points, info] = sample_refined_zero_set( ...
    predictor, coordinate_axes, chunk_size, root_axes, iterations, refinements)
%SAMPLE_REFINED_ZERO_SET Extract a scalar zero set on multiple grid axes.
% Each requested axis is refined by inserting one midpoint per interval per pass.
% The other axes (e.g. time or a single snapshot) are left unchanged.
% Grid values are shared across directions. All strictly sign-changing
% edges are bisected. Grid vertices with a zero value are included once.
% No reference points are used to construct the numerical point cloud.
if nargin < 5, iterations = 23; end
if nargin < 6, refinements = 1; end
validateattributes(refinements, {'numeric'}, {'scalar','positive','integer','finite'});
n = numel(coordinate_axes);
validateattributes(root_axes, {'numeric'}, ...
    {'integer','vector','nonempty','positive','<=',n});
validateattributes(iterations, {'numeric'}, ...
    {'integer','scalar','positive','finite'});
assert(numel(unique(root_axes)) == numel(root_axes), ...
    'Each root direction must be specified once.');
root_axes = reshape(root_axes,1,[]);
for j = 1:n
    u = coordinate_axes{j};
    validateattributes(u, {'numeric'}, {'vector','real','finite','nonempty'});
    u = double(u(:));
    assert(all(diff(u)>0),'Grid axes must be strictly increasing.');
    if ismember(j,root_axes)
        assert(numel(u)>1,'Each root axis needs at least two nodes.');
        for pass = 1:refinements
            v = zeros(2*numel(u)-1,1);
            v(1:2:end) = u;
            v(2:2:end) = (u(1:end-1)+u(2:end))/2;
            u = v;
        end
    end
    coordinate_axes{j} = u;
end
dims = cellfun(@numel,coordinate_axes);
grids = cell(1,n);
[grids{:}] = ndgrid(coordinate_axes{:});
X = zeros(prod(dims),n);
for j=1:n
    X(:,j) = grids{j}(:);
end
clear grids
F = evaluate_function_in_chunks(predictor,X,chunk_size);
if size(F,2)~=1 || ~isreal(F) || any(~isfinite(F))
    error('agrann:InvalidScalarField','Expected finite real scalar values.');
end
vertices = X(F==0,:);
out = cell(1,numel(root_axes));
counts = zeros(size(root_axes));
for i = 1:numel(root_axes)
    j = root_axes(i);
    stride = prod(dims(1:j-1));
    L = (1:numel(F)-stride)';
    L = L(mod(floor((L-1)/stride),dims(j)) < dims(j)-1);
    f = F(L); g = F(L+stride);
    L = L((f<0 & g>0) | (f>0 & g<0));
    counts(i) = numel(L);
    Y = X(L,:);
    if ~isempty(L)
        lo = Y(:,j);
        hi = X(L+stride,j);
        first_positive = F(L)>0;
        for it = 1:iterations
            Y(:,j) = (lo+hi)/2;
            mid = evaluate_function_in_chunks(predictor,Y,chunk_size);
            if ~isreal(mid) || any(~isfinite(mid))
                error('agrann:NonfiniteRoot','Invalid field on a bisection edge.');
            end
            left = (mid>0)~=first_positive | mid==0;
            hi(left) = Y(left,j);
            lo(~left | mid==0) = Y(~left | mid==0,j);
        end
        Y(:,j) = (lo+hi)/2;
    end
    out{i} = Y;
end
points = unique([vertices;vertcat(out{:})],'rows','stable');
info = struct('grid_size',dims,'root_axes',root_axes,...
    'brackets',counts,'exact_vertices',size(vertices,1),...
    'iterations',iterations,'point_count',size(points,1));
end
