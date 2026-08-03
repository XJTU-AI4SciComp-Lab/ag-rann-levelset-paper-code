function Pr = build_mesh(Pr)

Pr.x = linspace(2*Pr.r_x1, 2*Pr.r_x2, 100 * Pr.nlf);
Pr.p = linspace(2*Pr.r_p1, 2*Pr.r_p2, 100 * Pr.nlf);
% Pr.t = linspace(0, Pr.T, 100 * Pr.nlf);

x = linspace(Pr.r_x1, Pr.r_x2, Pr.nlf);
p = linspace(Pr.r_p1, Pr.r_p2, Pr.nlf);
t = linspace(0, Pr.T, Pr.nlf);

[Pr.xx, Pr.pp] = meshgrid(x, p);
[Pr.xxb, Pr.ppb] = meshgrid(linspace(Pr.r_x1, Pr.r_x2, Pr.nlf), linspace(Pr.r_p1, Pr.r_p2, Pr.nlf));

[Pr.xxx, Pr.ppp, Pr.ttt] = meshgrid(x, p, t);
