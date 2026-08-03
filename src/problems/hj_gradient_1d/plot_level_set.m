function s = plot_level_set(D, T, Pr)

switch D
    case 2
        figure
        hold on
        if isfield(Pr, 'real_x')
            plot(Pr.real_x(T, Pr.x), Pr.real_u(T, Pr.x), 'r', LineWidth=1.5);
        end
        if Pr.i == 2 && T == 1
            plot([0, 0], [-2 2], 'r', LineWidth=1.5)
        end
        if isfield(Pr, 'ind')
            [~, D] = knnsearch([Pr.ttt(Pr.ind) Pr.xxx(Pr.ind) Pr.ppp(Pr.ind)], [T * ones(size(Pr.xx(:)))  Pr.xx(:) Pr.pp(:)]);
            I = D < sqrt(((Pr.r_x2 - Pr.r_x1) / Pr.nlf) ^ 2 + ((Pr.r_p2 - Pr.r_p1) / Pr.nlf) ^ 2) / 2;
            V = nan * 0 * Pr.V;
            V(I) = Pr.V(I);
        else
            V = Pr.V;
        end


        contour(Pr.xx, Pr.pp, V, [0 0], LineWidth=1.5)
        axis(Pr.D(3:6))
    case 3
        figure
        if T == -1
            V = zeros(size(Pr.V)) * nan;
            V(Pr.ind) = Pr.V(Pr.ind);
        else
            V = Pr.V;
        end
        s = isosurface(Pr.xxx, Pr.ppp, Pr.ttt, reshape(V, Pr.nlf, Pr.nlf, Pr.nlf), 0);
        plot_filtered_isosurface( ...
            Pr.xxx, Pr.ppp, Pr.ttt, ...
            reshape(V, Pr.nlf, Pr.nlf, Pr.nlf), 0, ...
            Pr.plot_filter.minimum_component_area_ratio, ...
            Pr.plot_filter.area_evaluation_bounds, ...
            Pr.plot_filter.display_bounds);
        view(-38, 30);
        axis(Pr.D([3 4 5 6 1 2]))

    case 4
        figure
        scatter3(Pr.xxx(:), Pr.ppp(:), Pr.ttt(:), [], Pr.V);
        colorbar
        view(-38, 30);
end
