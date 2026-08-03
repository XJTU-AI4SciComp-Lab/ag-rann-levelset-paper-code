function Pr = sample_points(Pr, str, domain)

switch domain
    case 'unbounded'
        switch str
            case 'init1'
                Pr.ptbx = normrnd(Pr.ex, Pr.vx, [Pr.nb, 1]);
                Pr.ptbp = normrnd(Pr.ep, Pr.vp, [Pr.nb, 1]);
                Pr.ptb = [zeros(Pr.nb, 1) Pr.ptbx Pr.ptbp];
                % figure
                % scatter(Pr.ptbx, Pr.ptbp)
                
                Pr.ptit = linspace(0, Pr.T, Pr.ni(1))';
                Pr.ptix = normrnd(Pr.ex, Pr.vx, [Pr.ni(2) * Pr.ni(3), 1]);
                Pr.ptip = normrnd(Pr.ep, Pr.vp, [Pr.ni(2) * Pr.ni(3), 1]);
                [~, Pr.ptix] = ndgrid(Pr.ptit, Pr.ptix);
                [Pr.ptit, Pr.ptip] = ndgrid(Pr.ptit, Pr.ptip);
                Pr.ptit = Pr.ptit(:);
                Pr.ptix = Pr.ptix(:);
                Pr.ptip = Pr.ptip(:);
                Pr.pti = [Pr.ptit Pr.ptix Pr.ptip];
                figure
                scatter3(Pr.ptit, Pr.ptix, Pr.ptip)
        
                Pr.ni = prod(Pr.ni);

            case 'init2'
                Pr.ptbx = normrnd(Pr.ex, Pr.vx, [Pr.nb, 1]);
                Pr.ptbp = normrnd(Pr.ep, Pr.vp, [Pr.nb, 1]);
                Pr.ptb = [zeros(Pr.nb, 1) Pr.ptbx Pr.ptbp];
                % figure
                % scatter(Pr.ptbx, Pr.ptbp)

                Pr.ni = prod(Pr.ni);
                Pr.ptit = linspace(0, Pr.T, Pr.ni)';
                Pr.ptix = normrnd(Pr.ex, Pr.vx, [Pr.ni, 1]);
                Pr.ptip = normrnd(Pr.ep, Pr.vp, [Pr.ni, 1]);
                Pr.pti = [Pr.ptit Pr.ptix Pr.ptip];
                % figure
                % scatter3(Pr.ptit, Pr.ptix, Pr.ptip)

            case 'zero'
                Vi = Pr.atv([zeros(size(Pr.xxb(:))) Pr.xxb(:) Pr.ppb(:)] * Pr.W + Pr.b) * Pr.Ur;
                Vi_grid = reshape(Vi, size(Pr.xxb));
                hx = (Pr.r_x2 - Pr.r_x1) / (Pr.nlf - 1);
                hp = (Pr.r_p2 - Pr.r_p1) / (Pr.nlf - 1);
                [Vi_x, Vi_p] = gradient(Vi_grid, hx, hp);
                boundary_gradient_norm = hypot(Vi_x, Vi_p);
                boundary_distance = abs(Vi_grid) ./ ...
                    max(boundary_gradient_norm, eps);
                ind = find(boundary_distance < Pr.epsilon_A_boundary);
                % ind = (1 : length(Vi))';
                Pr.ptbx = Pr.xxb(ind);
                Pr.ptbp = Pr.ppb(ind);
                Pr.nb = size(ind, 1);
                % figure
                % scatter(Pr.ptbx, Pr.ptbp, 20, Vi(ind), 'filled');
                Pr.ptb = [zeros(Pr.nb, 1) Pr.ptbx Pr.ptbp];

                V_grid = reshape(Pr.V, size(Pr.ttt));
                ht = Pr.T / (Pr.nlf - 1);
                [V_x, V_p, V_t] = gradient(V_grid, hx, hp, ht);
                interior_gradient_norm = sqrt( ...
                    V_t .^ 2 + V_x .^ 2 + V_p .^ 2);
                interior_distance = abs(V_grid) ./ ...
                    max(interior_gradient_norm, eps);
                Pr.ind = find( ...
                    interior_distance < Pr.epsilon_A_interior);
                Pr.ptit = Pr.ttt(Pr.ind);
                Pr.ptix = Pr.xxx(Pr.ind);
                Pr.ptip = Pr.ppp(Pr.ind);
                Pr.ni = size(Pr.ind, 1);
                Pr.pti = [Pr.ptit Pr.ptix Pr.ptip];
        end

    case 'bounded'
        switch str

        end
end
