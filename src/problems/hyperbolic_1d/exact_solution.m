function Pr = exact_solution(Pr)

Pr.ni = [40 40 40];
Pr.nb = 5000;
Pr.m = 2000;
Pr.eta = 15;
Pr.I = 1;
Pr.atv = @(x) exp(-x .^ 2 / 2);
Pr.P = @(p) p;
Pr.m2 = 1000;
Pr.nlf = 51;

switch Pr.i
    case 1
        Pr.u0 = @(x) -sin(pi * x) .* abs(sin(pi * x)) .^ Pr.coeff;
        Pr.Q = @(t,x,p) zeros(size(x));
        Pr.real_x = @(t,x) x + Pr.u0(x) .* t;
        Pr.real_u = @(t,x) Pr.u0(x);
        Pr.r_x1 = -1.1; 
        Pr.r_x2 = 1.1; 
        Pr.r_p1 = -1.1; 
        Pr.r_p2 = 1.1; 
        Pr.D = [-1 1 -1.1 1.1 0 Pr.T];
    case 2
        Pr.u0 = @(x) sign(x);
        Pr.Q = @(t,x,p) zeros(size(x));
        Pr.real_x = @(t,x) x + Pr.u0(x) .* t;
        Pr.real_u = @(t,x) Pr.u0(x);
        Pr.r_x1 = -1;
        Pr.r_x2 = 1; 
        Pr.r_p1 = -1.1; 
        Pr.r_p2 = 1.1;
        Pr.D = [-1 1 -1.1 1.1 0 Pr.T];
    case 3         
        Pr.u0 = @(x) (1 - sign(x)) / 2;
        Pr.Q = @(t,x,p) zeros(size(x));
        Pr.real_x = @(t,x) x + Pr.u0(x) .* t;
        Pr.real_u = @(t,x) Pr.u0(x);
        Pr.r_x1 = -1.3;
        Pr.r_x2 = 1.3; 
        Pr.r_p1 = -0.3; 
        Pr.r_p2 = 1.3;
        Pr.D = [-1 1.1 -0.05 1.05 0 Pr.T];
    case 4
        Pr.u0 = @(x) - tanh(5 * x);
        Pr.Q = @(t,x,p) x;
        Pr.real_x = @(t,x) cos(t) .* x + sin(t) .* Pr.u0(x);
        Pr.real_u = @(t,x) -sin(t) .* x + cos(t) .* Pr.u0(x);
        Pr.r_x1 = -2; 
        Pr.r_x2 = 2; 
        Pr.r_p1 = -2; 
        Pr.r_p2 = 2; 
        Pr.D = [-1.5 1.5 -1.5 1.5 0 Pr.T];
end

% Determine the Gaussian sampling distribution directly from the current
% computational region Omega. NORMRND uses standard deviation, so vx and
% vp are the half-widths rather than the variances.
Pr.ex = (Pr.r_x1 + Pr.r_x2) / 2;
Pr.ep = (Pr.r_p1 + Pr.r_p2) / 2;
Pr.vx = (Pr.r_x2 - Pr.r_x1) / 2;
Pr.vp = (Pr.r_p2 - Pr.r_p1) / 2;

% Select a six-cell geometric neighborhood on the current reference grid.
Pr.tube_grid_cells = 6;
grid_denominator = Pr.nlf - 1;
hx = (Pr.r_x2 - Pr.r_x1) / grid_denominator;
hp = (Pr.r_p2 - Pr.r_p1) / grid_denominator;
ht = Pr.T / grid_denominator;
Pr.epsilon_A_boundary = Pr.tube_grid_cells * hypot(hx, hp);
Pr.epsilon_A_interior = Pr.tube_grid_cells * ...
    sqrt(ht ^ 2 + hx ^ 2 + hp ^ 2);
