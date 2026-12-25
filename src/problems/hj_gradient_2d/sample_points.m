function Pr = sample_points(Pr)
%SAMPLE_POINTS Shared initial collocation for both experiments.
% Draw initial-condition points first to preserve the seeded random stream.
Pr.ptbx = normrnd(Pr.ex, Pr.vx, [Pr.nb, 2]);
Pr.ptbp = normrnd(Pr.ep, Pr.vp, [Pr.nb, 2]);
Pr.ptb = [zeros(Pr.nb, 1), Pr.ptbx, Pr.ptbp];
time = linspace(0, Pr.T, Pr.ni)';
position = normrnd(Pr.ex, Pr.vx, [Pr.ni, 2]);
momentum = normrnd(Pr.ep, Pr.vp, [Pr.ni, 2]);
Pr.pti = [time, position, momentum];
end
