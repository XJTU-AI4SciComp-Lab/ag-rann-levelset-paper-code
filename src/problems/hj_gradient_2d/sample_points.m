function Pr = sample_points(Pr, str, domain)

switch domain
    case 'unbounded'
        switch str
            case 'init'
                Pr.ptbx = normrnd(Pr.ex, Pr.vx, [Pr.nb, 2]);
                Pr.ptbp = normrnd(Pr.ep, Pr.vp, [Pr.nb, 2]);
                Pr.ptb = [zeros(Pr.nb, 1) Pr.ptbx Pr.ptbp];
                % figure
                % scatter3(Pr.ptbx(:, 1), Pr.ptbx(:, 2), Pr.ptbp)

                Pr.ptit = linspace(0, Pr.T, Pr.ni)';
                Pr.ptix = normrnd(Pr.ex, Pr.vx, [Pr.ni, 2]);
                Pr.ptip = normrnd(Pr.ep, Pr.vp, [Pr.ni, 2]);
                Pr.pti = [Pr.ptit Pr.ptix Pr.ptip];
                % figure
                % scatter3(Pr.ptit, Pr.ptix, Pr.ptip)

            case 'zero'
                boundary_query = [ ...
                    zeros(size(Pr.xxxb1(:))), ...
                    Pr.xxxb1(:), Pr.xxxb2(:), ...
                    Pr.pppb1(:), Pr.pppb2(:)];
                Vi = evaluate_network( ...
                    boundary_query, Pr.W, Pr.b, Pr.Ur, ...
                    Pr.atv, Pr.evaluation_chunk_size);
                boundary_gradient_norm = evaluate_network_gradient_norm( ...
                    boundary_query, Pr.W, Pr.b, Pr.Ur, ...
                    Pr.diff1_atv, Pr.evaluation_chunk_size);
                boundary_distance = abs(Vi) ./ ...
                    max(boundary_gradient_norm, eps);

                ind = find( ...
                    boundary_distance(:, 1) < Pr.epsilon_A_boundary);
                Pr.ptbx1 = [Pr.xxxb1(ind) Pr.xxxb2(ind)];
                Pr.ptbp1 = [Pr.pppb1(ind) Pr.pppb2(ind)];
                Pr.nb1 = size(ind, 1);
                Pr.ptb1 = [zeros(Pr.nb1, 1) Pr.ptbx1 Pr.ptbp1];

                ind = find( ...
                    boundary_distance(:, 2) < Pr.epsilon_A_boundary);
                Pr.ptbx2 = [Pr.xxxb1(ind) Pr.xxxb2(ind)];
                Pr.ptbp2 = [Pr.pppb1(ind) Pr.pppb2(ind)];
                Pr.nb2 = size(ind, 1);
                Pr.ptb2 = [zeros(Pr.nb2, 1) Pr.ptbx2 Pr.ptbp2];

                interior_query = [ ...
                    Pr.ttttt(:), Pr.xxxxx1(:), Pr.xxxxx2(:), ...
                    Pr.ppppp1(:), Pr.ppppp2(:)];
                interior_gradient_norm = evaluate_network_gradient_norm( ...
                    interior_query, Pr.W, Pr.b, Pr.Ur, ...
                    Pr.diff1_atv, Pr.evaluation_chunk_size);
                interior_distance = abs(Pr.V) ./ ...
                    max(interior_gradient_norm, eps);

                Pr.ind1 = find( ...
                    interior_distance(:, 1) < Pr.epsilon_A_interior);
                Pr.ptit1 = Pr.ttttt(Pr.ind1);
                Pr.ptix1 = [Pr.xxxxx1(Pr.ind1) Pr.xxxxx2(Pr.ind1)];
                Pr.ptip1 = [Pr.ppppp1(Pr.ind1) Pr.ppppp2(Pr.ind1)];
                Pr.ni1 = size(Pr.ind1, 1);
                Pr.pti1 = [Pr.ptit1 Pr.ptix1 Pr.ptip1];

                Pr.ind2 = find( ...
                    interior_distance(:, 2) < Pr.epsilon_A_interior);
                Pr.ptit2 = Pr.ttttt(Pr.ind2);
                Pr.ptix2 = [Pr.xxxxx1(Pr.ind2) Pr.xxxxx2(Pr.ind2)];
                Pr.ptip2 = [Pr.ppppp1(Pr.ind2) Pr.ppppp2(Pr.ind2)];
                Pr.ni2 = size(Pr.ind2, 1);
                Pr.pti2 = [Pr.ptit2 Pr.ptix2 Pr.ptip2];
        end
end
