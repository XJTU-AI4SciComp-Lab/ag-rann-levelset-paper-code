function Pr = build_mesh(Pr)

Pr.x = linspace(Pr.r_x1, Pr.r_x2, 100 * Pr.nlf);
Pr.z = linspace(Pr.r_z1, Pr.r_z2, 100 * Pr.nlf);
Pr.p = linspace(Pr.r_p1, Pr.r_p2, 100 * Pr.nlf);

x = linspace(Pr.r_x1, Pr.r_x2, Pr.nlf);
z = linspace(Pr.r_z1, Pr.r_z2, Pr.nlf);
p = linspace(Pr.r_p1, Pr.r_p2, Pr.nlf);
t = linspace(0, Pr.T, Pr.nlf);
[Pr.tttt, Pr.xxxx, Pr.zzzz, Pr.pppp] = ndgrid(t, x, z, p);

[Pr.xxb, Pr.zzb, Pr.ppb] = meshgrid(linspace(Pr.r_x1, Pr.r_x2, Pr.nlf), linspace(Pr.r_z1, Pr.r_z2, Pr.nlf), linspace(Pr.r_p1, Pr.r_p2, Pr.nlf));

% x = linspace(Pr.r_x1 + (Pr.r_x1 - Pr.r_x2) / 2, Pr.r_x2 - (Pr.r_x1 - Pr.r_x2) / 2, Pr.nlf);
% p = linspace(Pr.r_p1 + (Pr.r_p1 - Pr.r_p2) / 2, Pr.r_p2 - (Pr.r_p1 - Pr.r_p2) / 2, Pr.nlf);
[Pr.xx, Pr.zz] = meshgrid(x, z);
[Pr.xxx, Pr.zzz, Pr.ppp] = meshgrid(x, z, p);
