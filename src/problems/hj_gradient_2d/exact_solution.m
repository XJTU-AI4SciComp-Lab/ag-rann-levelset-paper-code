function Pr = exact_solution(Pr)

Pr.u01 = @(x) 0.45 * cos(pi * x(:, 1)) .* (sin(pi * x(:, 2)) - 1);
Pr.u02 = @(x) 0.45 * cos(pi * x(:, 2)) .* (sin(pi * x(:, 1)) - 1);

Pr.r_x1 = -1.2; 
Pr.r_x2 = 1.2; 
Pr.r_p1 = -1.2; 
Pr.r_p2 = 1.2; 
Pr.D = [0 Pr.T -1 1 -1 1 -1 1 -1 1];

Pr.ex = (Pr.r_x1 + Pr.r_x2) / 2;
Pr.ep = (Pr.r_p1 + Pr.r_p2) / 2;
x_half_widths = [ ...
    (Pr.D(4) - Pr.D(3)) / 2, ...
    (Pr.D(6) - Pr.D(5)) / 2];
p_half_widths = [ ...
    (Pr.D(8) - Pr.D(7)) / 2, ...
    (Pr.D(10) - Pr.D(9)) / 2];
Pr.vx = mean(x_half_widths);
Pr.vp = mean(p_half_widths);

% Example 5 currently uses a three-cell adaptive tube.
Pr.tube_grid_cells = 3;
grid_denominator = Pr.nlf - 1;
hx = (Pr.r_x2 - Pr.r_x1) / grid_denominator;
hp = (Pr.r_p2 - Pr.r_p1) / grid_denominator;
ht = Pr.T / grid_denominator;
Pr.epsilon_A_boundary = Pr.tube_grid_cells * ...
    sqrt(2 * hx ^ 2 + 2 * hp ^ 2);
Pr.epsilon_A_interior = Pr.tube_grid_cells * ...
    sqrt(ht ^ 2 + 2 * hx ^ 2 + 2 * hp ^ 2);

end
