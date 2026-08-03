function Pr = build_mesh(Pr)

Pr.x = linspace(Pr.r_x1, Pr.r_x2, 100 * Pr.nlf);
Pr.p = linspace(Pr.r_p1, Pr.r_p2, 100 * Pr.nlf);

x = linspace(Pr.r_x1, Pr.r_x2, Pr.nlf);
p = linspace(Pr.r_p1, Pr.r_p2, Pr.nlf);
t = linspace(0, Pr.T, Pr.nlf);
[Pr.tttt, Pr.xxxx1, Pr.xxxx2, Pr.pppp] = ndgrid(t, x, x, p);

[Pr.xxb1, Pr.xxb2, Pr.ppb] = meshgrid(linspace(Pr.r_x1, Pr.r_x2, Pr.nlf), linspace(Pr.r_x1, Pr.r_x2, Pr.nlf), linspace(Pr.r_p1, Pr.r_p2, Pr.nlf));

% x = linspace(Pr.r_x1 + (Pr.r_x1 - Pr.r_x2) / 2, Pr.r_x2 - (Pr.r_x1 - Pr.r_x2) / 2, Pr.nlf);
% p = linspace(Pr.r_p1 + (Pr.r_p1 - Pr.r_p2) / 2, Pr.r_p2 - (Pr.r_p1 - Pr.r_p2) / 2, Pr.nlf);
[Pr.xx1, Pr.xx2] = meshgrid(linspace(2*Pr.r_x1, 2*Pr.r_x2, 100), linspace(2*Pr.r_x1, 2*Pr.r_x2, 100));
[Pr.xxx1, Pr.xxx2, Pr.ppp] = meshgrid(x, x, p);
