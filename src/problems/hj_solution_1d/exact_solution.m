function Pr = exact_solution(Pr)

Pr.r_x1 = -1.5; 
Pr.r_x2 = 1.5; 
Pr.r_z1 = -1.5; 
Pr.r_z2 = 1.5; 
Pr.r_p1 = -1.5; 
Pr.r_p2 = 1.5; 
Pr.ni = 100000;
Pr.nb = 5000;
Pr.m = 2000;
Pr.eta = 15;
Pr.nlf = 21;
Pr.D = [0, Pr.T, -1, 1, -1, 1, -1, 1];

switch Pr.i
    case 1
        Pr.u0 = @(x) x .^ 2 / 2;
        Pr.D1u0 = @(x) x;
    case 2
        Pr.u0 = @(x) -x .^ 2 / 2;
        Pr.D1u0 = @(x) -x;
    case 3
        Pr.u0 = @(x) -log(cosh(x));
        Pr.D1u0 = @(x) -sinh(x) ./ cosh(x);
    case 4
        Pr.ni = 200000;
        Pr.nb = 20000;
        Pr.m = 2000;
        Pr.eta = 15;
        Pr.nlf = 21;
        Pr.u0 = @(x) x;
        Pr.D1u0 = @(x) ones(size(x));
        Pr.r_x1 = -2.5; 
        Pr.r_x2 = 2.5; 
        Pr.r_z1 = -2.5; 
        Pr.r_z2 = 2.5; 
        Pr.r_p1 = -2.5; 
        Pr.r_p2 = 2.5; 
        Pr.D = [0, Pr.T, -2, 2, -2, 2, -2, 2];
end

Pr.ex = (Pr.r_x1 + Pr.r_x2) / 2;
Pr.ez = (Pr.r_z1 + Pr.r_z2) / 2;
Pr.ep = (Pr.r_p1 + Pr.r_p2) / 2;
Pr.vx = (Pr.r_x2 - Pr.r_x1) / 2;
Pr.vz = (Pr.r_z2 - Pr.r_z1) / 2;
Pr.vp = (Pr.r_p2 - Pr.r_p1) / 2;

Pr.tube_grid_cells = 3;
grid_denominator = Pr.nlf - 1;
hx = (Pr.r_x2 - Pr.r_x1) / grid_denominator;
hz = (Pr.r_z2 - Pr.r_z1) / grid_denominator;
hp = (Pr.r_p2 - Pr.r_p1) / grid_denominator;
ht = Pr.T / grid_denominator;
Pr.epsilon_A_boundary = Pr.tube_grid_cells * ...
    sqrt(hx ^ 2 + hz ^ 2 + hp ^ 2);
Pr.epsilon_A_interior = Pr.tube_grid_cells * ...
    sqrt(ht ^ 2 + hx ^ 2 + hz ^ 2 + hp ^ 2);
end
