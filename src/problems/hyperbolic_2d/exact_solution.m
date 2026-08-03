function Pr = exact_solution(Pr)

Pr.ni = 200000; 
Pr.nb = 20000; 
Pr.m = 2000; 
Pr.eta = 15; 
Pr.nlf = 31; 
Pr.atv = @(x) exp(-x .^ 2 / 2);
Pr.D = [0, Pr.T, -1, 1, -1, 1];

if Pr.I == 1
    Pr.u0 = @(x) 0.45 * cos(pi * x(:, 1)) .* (sin(pi * x(:, 2)) - 1);
    Pr.r_x1 = -1.2; 
    Pr.r_x2 = 1.2; 
    Pr.r_p1 = -1.2; 
    Pr.r_p2 = 1.2; 
elseif Pr.I == 2
    Pr.u0 = @(x) -(sign(x(:, 1)+1e-16) + 1) .* (sign(x(:, 2)+1e-16) + 1) / 4 - 0.2 * (-sign(x(:, 1)+1e-16) + 1) .* (sign(x(:, 2)+1e-16) + 1) / 4 + 0.5 * (-sign(x(:, 1)+1e-16) + 1) .* (-sign(x(:, 2)+1e-16) + 1) / 4;
    Pr.r_x1 = -1.5; 
    Pr.r_x2 = 1.5; 
    Pr.r_p1 = -1.5; 
    Pr.r_p2 = 1.5; 
end

Pr.real_x = @(t,x) x + Pr.u0(x) .* t;
Pr.real_u = @(t,x) Pr.u0(x);

Pr.ex = (Pr.r_x1 + Pr.r_x2) / 2;
Pr.ep = (Pr.r_p1 + Pr.r_p2) / 2;
Pr.vx = (Pr.r_x2 - Pr.r_x1) / 2;
Pr.vp = (Pr.r_p2 - Pr.r_p1) / 2;

Pr.tube_grid_cells = 3;
grid_denominator = Pr.nlf - 1;
hx = (Pr.r_x2 - Pr.r_x1) / grid_denominator;
hp = (Pr.r_p2 - Pr.r_p1) / grid_denominator;
ht = Pr.T / grid_denominator;
Pr.epsilon_A_boundary = Pr.tube_grid_cells * ...
    sqrt(2 * hx ^ 2 + hp ^ 2);
Pr.epsilon_A_interior = Pr.tube_grid_cells * ...
    sqrt(ht ^ 2 + 2 * hx ^ 2 + hp ^ 2);
end
