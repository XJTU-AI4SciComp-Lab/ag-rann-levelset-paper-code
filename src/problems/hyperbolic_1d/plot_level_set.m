function s = plot_level_set(D, T, Pr)

switch D
    case 2
        figure
        hold on
        reference_x = Pr.real_x(T, Pr.x);
        reference_level = Pr.real_u(T, Pr.x);
        plot(reference_x, reference_level, ...
            'r', LineWidth=1.5);
        if isfield(Pr, 'ind')
            [~, distance] = knnsearch( ...
                [Pr.ttt(Pr.ind) Pr.xxx(Pr.ind) Pr.ppp(Pr.ind)], ...
                [T * ones(size(Pr.xx(:))) Pr.xx(:) Pr.pp(:)]);
            keep = distance < sqrt( ...
                ((Pr.r_x2 - Pr.r_x1) / Pr.nlf) ^ 2 + ...
                ((Pr.r_p2 - Pr.r_p1) / Pr.nlf) ^ 2) / 2;
            V = nan * 0 * Pr.V;
            V(keep) = Pr.V(keep);
        else
            V = Pr.V;
        end

        if Pr.i == 3
            V(Pr.xx < T - 1) = nan;
        end

        plot_filtered_zero_contour( ...
            Pr.xx, Pr.pp, V, reference_x, reference_level, 1.5);
        axis(Pr.D(1:4))

    case 3
        figure
        if T == -1
            V = zeros(size(Pr.V)) * nan;
            V(Pr.ind) = Pr.V(Pr.ind);
        else
            V = Pr.V;
        end
        s = isosurface(Pr.xxx, Pr.ppp, Pr.ttt, ...
            reshape(V, Pr.nlf, Pr.nlf, Pr.nlf), 0);
        if Pr.i == 3
            V(Pr.xxx < Pr.ttt - 1) = nan;
        end
        plot_filtered_isosurface( ...
            Pr.xxx, Pr.ppp, Pr.ttt, ...
            reshape(V, Pr.nlf, Pr.nlf, Pr.nlf), 0, ...
            Pr.plot_filter.minimum_component_area_ratio, ...
            Pr.plot_filter.area_evaluation_bounds, ...
            Pr.plot_filter.display_bounds);
        axis(Pr.D)
        view(-38, 30);

    case 4
        figure
        scatter3(Pr.xxx(:), Pr.ppp(:), Pr.ttt(:), [], Pr.V);
        colorbar
        view(-38, 30);
end
