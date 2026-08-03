function z = signed_distance(Pr)

x1 = Pr.ptbx;
x1(x1(:, 1) > 0, 1) = 0;
x1(x1(:, 2) > 0, 2) = 0;
d1 = sqrt(sum(x1 .^ 2, 2) + (Pr.ptbp + 1) .^ 2);
x2 = Pr.ptbx;
x2(x2(:, 1) < 0, 1) = 0;
x2(x2(:, 2) > 0, 2) = 0;
d2 = sqrt(sum(x2 .^ 2, 2) + (Pr.ptbp + 0.2) .^ 2);
x3 = Pr.ptbx;
x3(x3(:, 1) < 0, 1) = 0;
x3(x3(:, 2) < 0, 2) = 0;
d3 = sqrt(sum(x3 .^ 2, 2) + (Pr.ptbp - 0.5) .^ 2);
x4 = Pr.ptbx;
x4(x4(:, 1) > 0, 1) = 0;
x4(x4(:, 2) < 0, 2) = 0;
d4 = sqrt(sum(x4 .^ 2, 2) + Pr.ptbp .^ 2);
x5 = Pr.ptbx;
x5(x5(:, 2) > 0, 2) = 0;
d5 = sqrt(sum(x5 .^ 2, 2) + (Pr.ptbp - (-0.2*(sign(Pr.ptbp + 0.2) + 1) / 2 - (-sign(Pr.ptbp + 1) + 1) / 2)) .^ 2);
x6 = Pr.ptbx;
x6(x6(:, 1) < 0, 1) = 0;
d6 = sqrt(sum(x6 .^ 2, 2) + (Pr.ptbp - (0.5*(sign(Pr.ptbp - 0.5) + 1) / 2 - (-0.2*sign(Pr.ptbp + 0.2) + 1) / 2)) .^ 2);
x7 = Pr.ptbx;
x7(x7(:, 2) < 0, 2) = 0;
d7 = sqrt(sum(x7 .^ 2, 2) + (Pr.ptbp - (0.5*(sign(Pr.ptbp - 0.5) + 1) / 2)) .^ 2);
x8 = Pr.ptbx;
x8(x8(:, 1) > 0, 1) = 0;
d8 = sqrt(sum(x8 .^ 2, 2) + (Pr.ptbp - ( - (-sign(Pr.ptbp + 1) + 1) / 2)) .^ 2);

z = min([d1 d2 d3 d4 d5 d6 d7 d8], [], 2) .* sign(Pr.ptbp - Pr.u0(Pr.ptbx));

end
