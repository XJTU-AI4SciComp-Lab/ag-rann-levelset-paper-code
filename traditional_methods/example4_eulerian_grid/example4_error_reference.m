function [points, scale, x0_range] = example4_error_reference(case_id)
%EXAMPLE4_ERROR_REFERENCE Exact samples for the comparison in Tables 4 and 5.
% Use the same initial positions, time nodes, clipping and coordinate order
% as hj_solution_1d/analyze_spacetime_error with the four paper configs.
% The Eulerian output times and the numerical point cloud are independent
% of this reference set. Points returned here are in physical coordinates.
validateattributes(case_id, {'numeric'}, {'scalar','integer','>=',1,'<=',4});
if case_id < 4
    T = 2;
    x0_range = [-1.5, 1.5];
    limit = 1;
else
    T = 2*pi;
    x0_range = [-2.5, 2.5];
    limit = 2;
end
[t, x0] = ndgrid(linspace(0,T,51), linspace(x0_range(1),x0_range(2),51));
t = t(:);
x0 = x0(:);
switch case_id
    case 1
        p = x0;
        S0 = x0.^2/2;
    case 2
        p = -x0;
        S0 = -x0.^2/2;
    case 3
        p = -sinh(x0)./cosh(x0);
        S0 = -log(cosh(x0));
    case 4
        x = cos(t).*x0 + sin(t);
        p = -sin(t).*x0 + cos(t);
        S = x0 + (x.*p - x0)/2;
end
if case_id < 4
    x = x0 + p.*t;
    S = S0 + p.^2.*t/2;
end
inside = abs(x)<=limit & abs(S)<=limit & abs(p)<=limit;
points = [t(inside), x(inside), S(inside), p(inside)];
scale = [T, 2*limit, 2*limit, 2*limit];
end
