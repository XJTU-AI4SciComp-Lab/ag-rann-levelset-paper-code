function points = refined_eulerian_zero_set(fields, time, x, z, p, config, problem)
%REFINED_EULERIAN_ZERO_SET Common zeroes from two families of sections.
% The gradient level-set field is independent of z: its initial data and
% all transport speeds are independent of z, and the z-step preserves
% constants. Solve its piecewise-linear crossings in p at fixed x and in
% x at fixed p. Both families sample the grid knots and quarter intervals.
% Bisect the first component in z on every resulting numerical line.
% All interpolants use the actual PDE grid. Reference points are not used.
tol = config.intersection_residual_tolerance;
iterations = 36;
x = x(:); z = z(:); p = p(:);
g = squeeze(fields(:,ceil(end/2),:,2));
gx = with_quarter_points(g);
gp = with_quarter_points(g.');
[i,p0] = bisect_crossings(gx,p,iterations);
[j,x1] = bisect_crossings(gp,x,iterations);
xx = with_quarter_points(x);
pp = with_quarter_points(p);
xp = unique([xx(i),p0; x1,pp(j)],'rows');
if isempty(xp)
    error("traditional:NoGradientContour", "No gradient contour at t=%g.", time)
end
first = griddedInterpolant({x,z,p},fields(:,:,:,1),'linear','none');
X = repmat(xp(:,1),1,numel(z)); P = repmat(xp(:,2),1,numel(z));
Z = repmat(z.',size(xp,1),1);
v = first(X,Z,P);
[line,z0] = bisect_crossings(v,z,iterations);
q = [xp(line,1),z0,xp(line,2)];
keep = q(:,1) >= problem.display_x(1) & q(:,1) <= problem.display_x(2) & ...
    q(:,2) >= problem.display_z(1) & q(:,2) <= problem.display_z(2) & ...
    q(:,3) >= problem.display_p(1) & q(:,3) <= problem.display_p(2);
q = unique(q(keep,:),'rows');
if isempty(q)
    error("traditional:EmptyCommonZeroSet","No displayed common zero at t=%g.",time)
end
second = griddedInterpolant({x,z,p},fields(:,:,:,2),'linear','none');
residual = max(abs([first(q(:,1),q(:,2),q(:,3)),second(q(:,1),q(:,2),q(:,3))]),[],'all');
if ~isfinite(residual) || residual > tol
    error("traditional:InvalidRoot","Residual %.8g exceeds tolerance at t=%.8g.",residual,time)
end
points = [repmat(time,size(q,1),1),q];
end

function B = with_quarter_points(A)
% Two midpoint passes give 4*n-3 sections on the interpolated grid.
B = with_midpoints(with_midpoints(A));
end

function B = with_midpoints(A)
B = zeros(2*size(A,1)-1,size(A,2));
B(1:2:end,:) = A;
B(2:2:end,:) = 0.5*(A(1:end-1,:)+A(2:end,:));
end

function [line,root] = bisect_crossings(values,axis_values,steps)
% A whole zero segment contributes its vertices. Include isolated nodal
% zeros up to roundoff, without moving ordinary sign-changing intervals.
values(abs(values) <= 64*eps(max(1,max(abs(values),[],'all')))) = 0;
[a,b] = find(values == 0);
[l,k] = find(values(:,1:end-1).*values(:,2:end) < 0);
id = sub2ind(size(values),l,k);
v0 = values(id); v1 = values(id+size(values,1));
lo = zeros(size(l)); hi = ones(size(l));
for it = 1:steps
    mid = 0.5*(lo+hi);
    vm = (1-mid).*v0 + mid.*v1;
    left = vm.*v0 <= 0;
    hi(left) = mid(left); lo(~left) = mid(~left);
end
line = [a;l];
root = [axis_values(b);axis_values(k) + 0.5*(lo+hi).*(axis_values(k+1)-axis_values(k))];
end
