function Pr = sample_points(Pr, str, domain)

switch domain
    case 'unbounded'
        switch str
            case 'init'
                Pr.ptbx = normrnd(Pr.ex, Pr.vx, [Pr.nb, 2]);
                Pr.ptbp = normrnd(Pr.ep, Pr.vp, [Pr.nb, 1]);
                Pr.ptb = [zeros(Pr.nb, 1) Pr.ptbx Pr.ptbp];
                % figure
                % scatter3(Pr.ptbx(:, 1), Pr.ptbx(:, 2), Pr.ptbp)

                Pr.ptit = linspace(0, Pr.T, Pr.ni)';
                Pr.ptix = normrnd(Pr.ex, Pr.vx, [Pr.ni, 2]);
                Pr.ptip = normrnd(Pr.ep, Pr.vp, [Pr.ni, 1]);
                Pr.pti = [Pr.ptit Pr.ptix Pr.ptip];
                % figure
                % scatter3(Pr.ptit, Pr.ptix, Pr.ptip)

            case 'zero'
                boundary_query = [ ...
                    zeros(size(Pr.xxb1(:))), Pr.xxb1(:), ...
                    Pr.xxb2(:), Pr.ppb(:)];
                Vi = Pr.atv(boundary_query * Pr.W + Pr.b) * Pr.Ur;
                boundary_gradient_norm = evaluate_network_gradient_norm( ...
                    boundary_query, Pr.W, Pr.b, Pr.Ur, ...
                    Pr.diff1_atv, Pr.evaluation_chunk_size);
                boundary_distance = abs(Vi) ./ ...
                    max(boundary_gradient_norm, eps);
                ind = find( ...
                    boundary_distance < Pr.epsilon_A_boundary);
                % ind = (1 : length(Vi))';
                Pr.ptbx = [Pr.xxb1(ind) Pr.xxb2(ind)];
                Pr.ptbp = Pr.ppb(ind);
                Pr.nb = size(ind, 1);
                % figure
                % scatter3(Pr.ptbx(:, 1), Pr.ptbx(:, 2), Pr.ptbp, 20, Vi(ind), 'filled');
                Pr.ptb = [zeros(Pr.nb, 1) Pr.ptbx Pr.ptbp];

                interior_query = [ ...
                    Pr.tttt(:), Pr.xxxx1(:), ...
                    Pr.xxxx2(:), Pr.pppp(:)];
                interior_gradient_norm = evaluate_network_gradient_norm( ...
                    interior_query, Pr.W, Pr.b, Pr.Ur, ...
                    Pr.diff1_atv, Pr.evaluation_chunk_size);
                interior_distance = abs(Pr.V) ./ ...
                    max(interior_gradient_norm, eps);
                Pr.ind = find( ...
                    interior_distance < Pr.epsilon_A_interior);
                Pr.ptit = Pr.tttt(Pr.ind);
                Pr.ptix = [Pr.xxxx1(Pr.ind) Pr.xxxx2(Pr.ind)];
                Pr.ptip = Pr.pppp(Pr.ind);
                Pr.ni = size(Pr.ind, 1);
                Pr.pti = [Pr.ptit Pr.ptix Pr.ptip];
        end
end
