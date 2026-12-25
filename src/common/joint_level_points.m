function [points, diagnostics] = joint_level_points(Pr, time, predictor, support)
%JOINT_LEVEL_POINTS Extract the common zero set for Examples 4 and 5.
% An empty TIME denotes the full four-dimensional (t,x,S,p) comparison.
% Otherwise TIME is held fixed in the (x1,x2,p1,p2) comparison.
% The optional callbacks allow a blocked accelerator or a mapped support
% mask without changing the geometry or the two-plane search.
spacetime = isempty(time);
if spacetime
    count = Pr.full_grid_size;
    box = [0 Pr.T Pr.r_x1 Pr.r_x2 Pr.r_z1 Pr.r_z2 Pr.r_p1 Pr.r_p2];
    bounds = Pr.D;
    planes = [3 4;3 2];   % (S,p), then (S,x)
    embed = @(x) x;
    rho = sqrt(Pr.T^2+(Pr.r_x2-Pr.r_x1)^2+(Pr.r_p2-Pr.r_p1)^2)/count;
else
    count = Pr.zero_level_grid_size;
    box = [Pr.r_x1 Pr.r_x2 Pr.r_x1 Pr.r_x2 Pr.r_p1 Pr.r_p2 Pr.r_p1 Pr.r_p2];
    bounds = Pr.D(3:10);
    planes = [3 4;1 2];   % (p1,p2), then (x1,x2)
    embed = @(x) [time*ones(size(x,1),1),x];
    rho = sqrt(Pr.T^2+2*(Pr.r_x2-Pr.r_x1)^2+2*(Pr.r_p2-Pr.r_p1)^2)/(2*count);
end
% Keep the physical support radius independent of extraction density.
N = 2*count - 1;
screen = [];
if isfield(Pr, 'extraction_grid_size')
    N = Pr.extraction_grid_size;
    validateattributes(N, {'numeric'}, {'scalar', 'integer', '>=', 3});
end
if nargin < 3 || isempty(predictor)
    predictor = @(x) evaluate_network(x,Pr.W,Pr.b,Pr.Ur,Pr.atv,Pr.evaluation_chunk_size);
    if N >= 100 && isfield(Pr, 'extraction_grid_size')
        % For a Gaussian sum, Chebyshev interpolation screens distant
        % nodes. Brackets and all bisections use the original network.
        [predictor, on_gpu] = gaussian_pair_predictor(Pr, predictor);
        screen = struct('W', Pr.W(end-3:end,:), 'C', Pr.Ur, 'on_gpu', on_gpu);
    end
end
if nargin<4
    support = [];
    if isfield(Pr,'ind1')
        % Keep the original physical neighborhood because the collocation
        % cloud is unchanged. Only the numerical extraction lattice is finer.
        support = @(x) near_both(embed(x),Pr.pti1,Pr.pti2,rho);
    end
end
axes4 = cell(1,4);
for k=1:4
    nodes=linspace(box(2*k-1),box(2*k),N);
    if spacetime && isfield(Pr, "extraction_grid_size")
        % Include every cell that intersects the requested target region,
        % including cells straddling either boundary of the target.
        step=(nodes(end)-nodes(1))/(N-1);
        keep=(nodes+step >= bounds(2*k-1)-1e-12 & nodes-step<=bounds(2*k)+1e-12);
        nodes=nodes(keep);
    end
    axes4{k}=nodes;
end
[roots,diagnostics] = extract_joint_zero_bisection( ...
    @(x) predictor(embed(x)),axes4,planes,bounds,support,23,screen);
for sweep=1:2,diagnostics(sweep).nominal_grid=N;end
points = embed(roots);
end

function keep = near_both(query,cloud1,cloud2,radius)
[~,d1] = knnsearch(cloud1,query);
[~,d2] = knnsearch(cloud2,query);
keep = d1 < radius & d2 < radius;
end
