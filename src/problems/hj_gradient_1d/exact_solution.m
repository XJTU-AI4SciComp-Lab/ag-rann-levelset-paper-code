function Pr = exact_solution(Pr)

Pr.r_x1 = -2; 
Pr.r_x2 = 2; 
Pr.r_p1 = -2; 
Pr.r_p2 = 2; 
Pr.D = [0, Pr.T, -1, 1, -1, 1];
Pr.atv = @(x) exp(-x .^ 2 / 2);
Pr.ni = 20000; 
Pr.nb = 5000;
Pr.m = 2000; 
Pr.eta = 15;
Pr.nlf = 51; 


switch Pr.i
    case 1
        Pr.u0 = @(x) x;
        Pr.real_x = @(t,x) x;
        Pr.real_u = @(t,x) x ./ (t + 1);
    case 2
        Pr.u0 = @(x) -x;
        Pr.real_x = @(t,x) x;
        Pr.real_u = @(t,x) x ./ (t - 1);
    case 3
        Pr.u0 = @(x) -tanh(x);
        Pr.real_x = @(t,x) x + Pr.u0(x) .* t;
        Pr.real_u = @(t,x) Pr.u0(x);
        Pr.r_x1 = -2.5; 
        Pr.r_x2 = 2.5; 
        Pr.r_p1 = -2.5; 
        Pr.r_p2 = 2.5;
    case 4
        Pr.u0 = @(x) ones(size(x));
        Pr.real_x = @(t,x) x;
        Pr.real_u = @(t,x) -x .* tan(t) + 1 ./ cos(t);
        Pr.r_x1 = -2.5; 
        Pr.r_x2 = 2.5; 
        Pr.r_p1 = -2.5; 
        Pr.r_p2 = 2.5;
        Pr.D = [0, Pr.T, -2, 2, -2, 2];
    case 5
        Pr.u0 = @(x) -0.45 * cos(pi * x) .* (sin(pi * x) - 1);
        Pr.real_x = @(t,x) x + Pr.u0(x) .* t;
        Pr.real_u = @(t,x) Pr.u0(x);

end

Pr.ex = (Pr.r_x1 + Pr.r_x2) / 2;
Pr.ep = (Pr.r_p1 + Pr.r_p2) / 2;
Pr.vx = (Pr.r_x2 - Pr.r_x1) / 2;
Pr.vp = (Pr.r_p2 - Pr.r_p1) / 2;

Pr.tube_grid_cells = 6;
grid_denominator = Pr.nlf - 1;
hx = (Pr.r_x2 - Pr.r_x1) / grid_denominator;
hp = (Pr.r_p2 - Pr.r_p1) / grid_denominator;
ht = Pr.T / grid_denominator;
Pr.epsilon_A_boundary = Pr.tube_grid_cells * hypot(hx, hp);
Pr.epsilon_A_interior = Pr.tube_grid_cells * ...
    sqrt(ht ^ 2 + hx ^ 2 + hp ^ 2);
end
