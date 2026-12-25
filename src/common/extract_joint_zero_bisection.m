function [points, diagnostics] = extract_joint_zero_bisection( ...
    predictor, axes4, planes, bounds, support, levels, screen)
%EXTRACT_JOINT_ZERO_BISECTION Intersect two sampled fields in coordinate planes.
% The four grid axes are physical coordinates. For each row of PLANES, the
% two indicated coordinates are varied, with the other two fixed at grid
% nodes. The same field samples on the full 4-D lattice serve both sweeps.
% Keep a rectangle only if BOTH fields bracket zero at its corners. Bisect
% both coordinates and keep ALL qualifying children. At the last level the
% midpoint must pass an independent two-component residual test.
% SUPPORT is empty or a function acting on physical grid vertices. A parent
% cell is supported if at least one corner satisfies the training-cloud gate.
% No exact field or reference samples are used in this extraction.

if nargin < 6 || isempty(levels), levels = 23; end
if nargin < 5, support = []; end
validateattributes(levels,{'numeric'},{'scalar','integer','positive'});
assert(isequal(size(planes),[2 2]) && all(planes(:)>=1 & planes(:)<=4));
assert(all(planes(:,1)~=planes(:,2)) && numel(axes4)==4);
sizes = cellfun(@numel,axes4);
strides = [1 cumprod(sizes(1:end-1))];
spacing = zeros(1,4);
for j = 1:4
    spacing(j) = (axes4{j}(end)-axes4{j}(1))/(sizes(j)-1);
    assert(spacing(j)>0 && max(abs(diff(axes4{j})-spacing(j)))<1e-10);
end
low = bounds(1:2:end); high = bounds(2:2:end);
block = 131072;
ns = prod(sizes);
if nargin>=7 && ~isempty(screen)
    [signs,info]=screen_lattice(predictor,axes4,screen);
else
    info = [];
    signs = zeros(ns,2,'int8');
    for first = 1:block:ns
        rows = (first:min(first+block-1,ns))';
        signs(rows,:) = node_sign(predictor,grid_points(rows,axes4,sizes));
    end
end
sets = cell(2,1);
diagnostics = struct([]);
for sweep = 1:2
    pair = planes(sweep,:);
    ix = qualifying_indices(signs,pair,sizes,strides,block);
    x = grid_points(ix,axes4,sizes);
    a = zeros(1,4); b = a;
    a(pair(1)) = spacing(pair(1));
    b(pair(2)) = spacing(pair(2));
    within = all(x<=high & x+a+b>=low,2);
    ix = ix(within);
    x = x(within,:);
    n0 = size(x,1);
    if ~isempty(info) && ~isempty(ix)
        % Validate the actual brackets on every proposed parent cell.
        offsets=[0 strides(pair) sum(strides(pair))];
        check=unique(reshape(ix+offsets,[],1));
        for q=1:block:numel(check)
            ids=check(q:min(q+block-1,numel(check)));
            direct=node_sign(predictor,grid_points(ids,axes4,sizes));
            assert(isequal(signs(ids,:),direct),'Direct corner check failed')
        end
    end
    if ~isempty(support) && ~isempty(ix)
        corner = [0 strides(pair) sum(strides(pair))];
        [node,~,map] = unique(reshape(ix+corner,[],1));
        pass = support(grid_points(node,axes4,sizes));
        keep = any(reshape(pass(map),[],4),2);
        ix = ix(keep);
        x = x(keep,:);
    end
    n1 = size(x,1);
    corners = [signs(ix,:),signs(ix+strides(pair(1)),:), ...
        signs(ix+strides(pair(2)),:),signs(ix+sum(strides(pair)),:)];
    for iter = 1:levels
        if isempty(x), break; end
        a = a/2; b = b/2;
        [x,corners] = split_cells(x,corners,a,b,predictor);
    end
    x = x+(a+b)/2;
    x = x(all(x>=low & x<=high,2),:);
    n2 = size(x,1);
    if ~isempty(x)
        residual = max(abs(predictor(x)),[],2);
        keep = isfinite(residual) & residual<=1e-7;
        x = x(keep,:);
        maxResidual = max([0;residual(keep)]);
    else
        maxResidual = 0;
    end
    sets{sweep} = x;
    diagnostics(sweep).screen=info;
    diagnostics(sweep).plane = pair;
    diagnostics(sweep).grid_size = sizes;
    diagnostics(sweep).levels = levels;
    diagnostics(sweep).brackets = n0;
    diagnostics(sweep).supported = n1;
    diagnostics(sweep).final_rectangles = n2;
    diagnostics(sweep).accepted = size(x,1);
    diagnostics(sweep).max_residual = maxResidual;
end
points = unique(vertcat(sets{:}),'rows','stable');
end

function S = node_sign(predictor,x)
f = predictor(x);
assert(size(f,2)==2 && size(f,1)==size(x,1) && all(isfinite(f(:))));
S = int8(sign(f));
end

function x = grid_points(ix,axes4,sizes)
sub = cell(1,4);
[sub{:}] = ind2sub(sizes,ix);
x = zeros(numel(ix),4);
for c = 1:4
    x(:,c) = reshape(axes4{c}(sub{c}),[],1);
end
end

function ix = qualifying_indices(signs,pair,sizes,strides,block)
% Use contiguous reads for the first field. Remove wrapped multi-indices
% after this conservative screen, before any cell can enter subdivision.
step = strides(pair);
ns = size(signs,1)-sum(step);
block=max(block,2^20);
out=cell(ceil(ns/block),1);
for i=1:numel(out)
    p=(i-1)*block+1; q=min(i*block,ns);
    s=signs(p:q,1)+signs(p+step(1):q+step(1),1)+...
       signs(p+step(2):q+step(2),1)+signs(p+sum(step):q+sum(step),1);
    ids=(p-1)+find(abs(s)<4);
    s=signs(ids,2)+signs(ids+step(1),2)+signs(ids+step(2),2)+signs(ids+sum(step),2);
    ids=ids(abs(s)<4);
    for j=1:2
        ids=ids(mod(floor((ids-1)/step(j)),sizes(pair(j)))<sizes(pair(j))-1);
    end
    out{i}=ids;
end
ix=vertcat(out{:});
end
function [xnext,snext] = split_cells(x,corners,a,b,predictor)
% New samples are the four edge midpoints and the center of each rectangle.
% Corner order for every cell is [00,10,01,11], with two signs per corner.
f = node_sign(predictor,[x+a; x+b; x+a+b; x+2*a+b; x+a+2*b]);
f = reshape(permute(reshape(f,size(x,1),5,2),[1 3 2]),size(x,1),10);
s = [corners f];
child = [1 5 6 7; 5 2 7 8; 6 7 3 9; 7 8 9 4];
offset = [zeros(1,4); a; b; a+b];
xs = cell(4,1); ss = cell(4,1);
for q = 1:4
    jj = child(q,:)*2;
    ids = reshape([jj-1;jj],1,8);
    z = s(:,ids);
    valid = abs(z(:,1)+z(:,3)+z(:,5)+z(:,7))<4 & ...
            abs(z(:,2)+z(:,4)+z(:,6)+z(:,8))<4;
    xs{q} = x(valid,:)+offset(q,:);
    ss{q} = z(valid,:);
end
xnext = vertcat(xs{:});
snext = vertcat(ss{:});
end
