function Pr = sample_points(Pr, str, domain)

switch domain
    case 'unbounded'
        switch str
            case 'init'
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
                boundary_query = [ ...
                    zeros(size(Pr.xxb(:))), Pr.xxb(:), Pr.ppb(:)];
                Vi = evaluate_network( ...
                    boundary_query, Pr.W, Pr.b, Pr.Ur, ...
                    Pr.atv, Pr.evaluation_chunk_size);
                boundary_gradient_norm = evaluate_network_gradient_norm( ...
                    boundary_query, Pr.W, Pr.b, Pr.Ur, ...
                    Pr.diff1_atv, Pr.evaluation_chunk_size);
                boundary_distance = abs(Vi) ./ ...
                    max(boundary_gradient_norm, eps);
                ind = find( ...
                    boundary_distance < Pr.epsilon_A_boundary);
                % ind = (1 : length(Vi))';
                Pr.ptbx = Pr.xxb(ind);
                Pr.ptbp = Pr.ppb(ind);
                Pr.nb = size(ind, 1);
                % figure
                % scatter(Pr.ptbx, Pr.ptbp, 20, Vi(ind), 'filled');
                Pr.ptb = [zeros(Pr.nb, 1) Pr.ptbx Pr.ptbp];

                interior_query = [ ...
                    Pr.ttt(:), Pr.xxx(:), Pr.ppp(:)];
                interior_gradient_norm = evaluate_network_gradient_norm( ...
                    interior_query, Pr.W, Pr.b, Pr.Ur, ...
                    Pr.diff1_atv, Pr.evaluation_chunk_size);
                interior_distance = abs(Pr.V) ./ ...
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
