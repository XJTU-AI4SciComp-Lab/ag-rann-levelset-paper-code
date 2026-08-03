function Pr = sample_points(Pr, str, domain)

switch domain
    case 'unbounded'
        switch str
            case 'init'
                Pr.ptbx = normrnd(Pr.ex, Pr.vx, [Pr.nb, 1]);
                Pr.ptbz = normrnd(Pr.ez, Pr.vz, [Pr.nb, 1]);
                Pr.ptbp = normrnd(Pr.ep, Pr.vp, [Pr.nb, 1]);
                Pr.ptb = [zeros(Pr.nb, 1) Pr.ptbx Pr.ptbz Pr.ptbp];
                % figure
                % scatter3(Pr.ptbx(:, 1), Pr.ptbx(:, 2), Pr.ptbp)

                Pr.ptit = linspace(0, Pr.T, Pr.ni)';
                Pr.ptix = normrnd(Pr.ex, Pr.vx, [Pr.ni, 1]);
                Pr.ptiz = normrnd(Pr.ez, Pr.vz, [Pr.ni, 1]);
                Pr.ptip = normrnd(Pr.ep, Pr.vp, [Pr.ni, 1]);
                Pr.pti = [Pr.ptit Pr.ptix Pr.ptiz Pr.ptip];
                % figure
                % scatter3(Pr.ptit, Pr.ptix, Pr.ptip)

            case 'zero'
                boundary_query = [ ...
                    zeros(size(Pr.xxb(:))), Pr.xxb(:), ...
                    Pr.zzb(:), Pr.ppb(:)];
                V = evaluate_network( ...
                    boundary_query, Pr.W, Pr.b, Pr.Ur, ...
                    Pr.atv, Pr.evaluation_chunk_size);
                boundary_gradient_norm = evaluate_network_gradient_norm( ...
                    boundary_query, Pr.W, Pr.b, Pr.Ur, ...
                    Pr.diff1_atv, Pr.evaluation_chunk_size);
                boundary_distance = abs(V) ./ ...
                    max(boundary_gradient_norm, eps);

                ind = find( ...
                    boundary_distance(:, 1) < Pr.epsilon_A_boundary);
                Pr.ptbx1 = Pr.xxb(ind);
                Pr.ptbz1 = Pr.zzb(ind);
                Pr.ptbp1 = Pr.ppb(ind);
                Pr.nb1 = size(ind, 1);
                Pr.ptb1 = [zeros(Pr.nb1, 1) Pr.ptbx1 Pr.ptbz1 Pr.ptbp1];

                ind = find( ...
                    boundary_distance(:, 2) < Pr.epsilon_A_boundary);
                Pr.ptbx2 = Pr.xxb(ind);
                Pr.ptbz2 = Pr.zzb(ind);
                Pr.ptbp2 = Pr.ppb(ind);
                Pr.nb2 = size(ind, 1);
                Pr.ptb2 = [zeros(Pr.nb2, 1) Pr.ptbx2 Pr.ptbz2 Pr.ptbp2];
                
                interior_query = [ ...
                    Pr.tttt(:), Pr.xxxx(:), ...
                    Pr.zzzz(:), Pr.pppp(:)];
                V = evaluate_network( ...
                    interior_query, Pr.W, Pr.b, Pr.Ur, ...
                    Pr.atv, Pr.evaluation_chunk_size);
                interior_gradient_norm = evaluate_network_gradient_norm( ...
                    interior_query, Pr.W, Pr.b, Pr.Ur, ...
                    Pr.diff1_atv, Pr.evaluation_chunk_size);
                interior_distance = abs(V) ./ ...
                    max(interior_gradient_norm, eps);
                Pr.ind1 = find( ...
                    interior_distance(:, 1) < Pr.epsilon_A_interior);
                Pr.ptit1 = Pr.tttt(Pr.ind1);
                Pr.ptix1 = Pr.xxxx(Pr.ind1);
                Pr.ptiz1 = Pr.zzzz(Pr.ind1);
                Pr.ptip1 = Pr.pppp(Pr.ind1);
                Pr.ni1 = size(Pr.ind1, 1);
                Pr.pti1 = [Pr.ptit1 Pr.ptix1 Pr.ptiz1 Pr.ptip1];

                Pr.ind2 = find( ...
                    interior_distance(:, 2) < Pr.epsilon_A_interior);
                Pr.ptit2 = Pr.tttt(Pr.ind2);
                Pr.ptix2 = Pr.xxxx(Pr.ind2);
                Pr.ptiz2 = Pr.zzzz(Pr.ind2);
                Pr.ptip2 = Pr.pppp(Pr.ind2);
                Pr.ni2 = size(Pr.ind2, 1);
                Pr.pti2 = [Pr.ptit2 Pr.ptix2 Pr.ptiz2 Pr.ptip2];
        end
end
