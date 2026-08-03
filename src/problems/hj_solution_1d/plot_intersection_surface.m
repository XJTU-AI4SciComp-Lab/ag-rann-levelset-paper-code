function plot_intersection_surface(T, Pr)

figure
Pr.V1 = reshape(Pr.atv([T * ones(numel(Pr.xxx), 1) Pr.xxx(:) Pr.zzz(:) Pr.ppp(:)] * Pr.W + Pr.b) * Pr.Ur(:, 1), Pr.nlf, Pr.nlf, Pr.nlf);
Pr.V2 = reshape(Pr.atv([T * ones(numel(Pr.xxx), 1) Pr.xxx(:) Pr.zzz(:) Pr.ppp(:)] * Pr.W + Pr.b) * Pr.Ur(:, 2), Pr.nlf, Pr.nlf, Pr.nlf);
if isfield(Pr, 'ind1')
    [~, D] = knnsearch(Pr.pti1, [T * ones(numel(Pr.xxx), 1) Pr.xxx(:) Pr.zzz(:) Pr.ppp(:)]);
    I = D < sqrt(((Pr.T - 0) / Pr.nlf) ^ 2 + ((Pr.r_x2 - Pr.r_x1) / Pr.nlf) ^ 2 + ((Pr.r_p2 - Pr.r_p1) / Pr.nlf) ^ 2) / 2;
    V1 = nan * 0 * Pr.V1;
    V1(I) = Pr.V1(I);
    D = min(pdist2([T * ones(numel(Pr.xxx), 1) Pr.xxx(:) Pr.zzz(:) Pr.ppp(:)], Pr.pti2), [], 2);
    I = D < sqrt(((Pr.T - 0) / Pr.nlf) ^ 2 + ((Pr.r_x2 - Pr.r_x1) / Pr.nlf) ^ 2 + ((Pr.r_p2 - Pr.r_p1) / Pr.nlf) ^ 2) / 2;
    V2 = nan * 0 * Pr.V2;
    V2(I) = Pr.V2(I);
else
    V1 = Pr.V1;
    V2 = Pr.V2;
end
isosurface(Pr.xxx, Pr.zzz, Pr.ppp, V1, 0);
isosurface(Pr.xxx, Pr.zzz, Pr.ppp, V2, 0);
