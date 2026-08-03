function Pr = build_mesh(Pr)

Pr.x = linspace(Pr.r_x1, Pr.r_x2, 100 * Pr.nlf);
Pr.p = linspace(Pr.r_p1, Pr.r_p2, 100 * Pr.nlf);

x = linspace(Pr.r_x1, Pr.r_x2, Pr.nlf);
p = linspace(Pr.r_p1, Pr.r_p2, Pr.nlf);
t = linspace(0, Pr.T, Pr.nlf);
[Pr.ttttt, Pr.xxxxx1, Pr.xxxxx2, Pr.ppppp1, Pr.ppppp2] = ndgrid(t, x, x, p, p);

[Pr.xxxb1, Pr.xxxb2, Pr.pppb1, Pr.pppb2] = ndgrid(linspace(Pr.r_x1, Pr.r_x2, Pr.nlf), linspace(Pr.r_x1, Pr.r_x2, Pr.nlf), linspace(Pr.r_p1, Pr.r_p2, Pr.nlf), linspace(Pr.r_p1, Pr.r_p2, Pr.nlf));

% x = linspace(Pr.r_x1 + (Pr.r_x1 - Pr.r_x2) / 2, Pr.r_x2 - (Pr.r_x1 - Pr.r_x2) / 2, Pr.nlf);
% p = linspace(Pr.r_p1 + (Pr.r_p1 - Pr.r_p2) / 2, Pr.r_p2 - (Pr.r_p1 - Pr.r_p2) / 2, Pr.nlf);
[Pr.xx1, Pr.xx2] = meshgrid(x, x);
[Pr.xxx1, Pr.xxx2, Pr.ppp1, Pr.ppp2] = ndgrid(x, x, p, p);
