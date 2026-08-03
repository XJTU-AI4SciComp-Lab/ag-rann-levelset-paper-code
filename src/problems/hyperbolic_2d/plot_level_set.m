function plot_level_set(T, Pr)

if isfield(Pr, 'ind')
    D = [Pr.tttt(Pr.ind) Pr.xxxx1(Pr.ind) Pr.xxxx2(Pr.ind) Pr.pppp(Pr.ind)];
    I = abs(Pr.tttt(Pr.ind) - T) < 0.01;
    [~, D] = knnsearch(D(I, :), [T * ones(size(Pr.xxx1(:))) Pr.xxx1(:) Pr.xxx2(:) Pr.ppp(:)]);
    I = D < sqrt(2 * ((Pr.r_x2 - Pr.r_x1) / Pr.nlf) ^ 2 + ((Pr.r_p2 - Pr.r_p1) / Pr.nlf) ^ 2) / 2;
    V = nan * 0 * Pr.V;
    V(I) = Pr.V(I);
else
    V = Pr.V;
end
view(3);
if Pr.I == 1
    axis([-1 1 -1 1 -1 1])
elseif Pr.I == 2
    axis([-1 1 -1 1 -1.2 0.8])
end

figure
plot_filtered_isosurface( ...
    Pr.xxx1, Pr.xxx2, Pr.ppp, V, 0, ...
    Pr.plot_filter.minimum_component_area_ratio, ...
    Pr.plot_filter.area_evaluation_bounds, ...
    Pr.plot_filter.display_bounds);
view(3);
if Pr.I == 1
    axis([-1 1 -1 1 -1 1])
elseif Pr.I == 2
    axis([-1 1 -1 1 -1.2 0.8])
end

end
