function P = find_zero_level_set_3d(Pr, It)

n = 20;

t = linspace(0, Pr.T, n);
x = linspace(Pr.D(3), Pr.D(4), n);
p = linspace(Pr.D(5), Pr.D(6), n);
[tttt, xxxx1, xxxx2, pppp] = ndgrid(t, x, x, p);

predictor = @(points) ...
    Pr.atv(points * Pr.W + Pr.b) * Pr.Ur;
initial_points = [tttt(:), xxxx1(:), xxxx2(:), pppp(:)];
V = sign(reshape(evaluate_function_in_chunks( ...
    predictor, initial_points, Pr.evaluation_chunk_size), ...
    n, n, n, n));

I = V + cat(1, zeros(1, n, n, n), V(1:end-1,:,:,:)) == 0 | ...
    V + cat(1, V(2:end,:,:,:), zeros(1, n, n, n)) == 0 | ...
    V + cat(2, zeros(n, 1, n, n), V(:,1:end-1,:,:)) == 0 | ...
    V + cat(2, V(:,2:end,:,:), zeros(n, 1, n, n)) == 0 | ...
    V + cat(3, zeros(n, n, 1, n), V(:,:,1:end-1,:)) == 0 | ...
    V + cat(3, V(:,:,2:end,:), zeros(n, n, 1, n)) == 0 | ...
    V + cat(4, zeros(n, n, n, 1), V(:,:,:,1:end-1)) == 0 | ...
    V + cat(4, V(:,:,:,2:end), zeros(n, n, n, 1)) == 0;

P = [tttt(I) xxxx1(I) xxxx2(I) pppp(I)];

[~, D] = knnsearch(Pr.pti, P);
I = D < sqrt(((Pr.T - 0) / n) ^ 2 + 2 * ((Pr.r_x2 - Pr.r_x1) / n) ^ 2 + ((Pr.r_p2 - Pr.r_p1) / n) ^ 2);
P = P(I, :);


h = [Pr.T, Pr.r_x2 - Pr.r_x1, Pr.r_x2 - Pr.r_x1, Pr.r_p2 - Pr.r_p1] / (n - 1);
[h1, h2, h3, h4] = ndgrid([-h(1) 0 h(1)], [-h(2) 0 h(2)], [-h(3) 0 h(3)], [-h(4) 0 h(4)]);
h = [h1(:) h2(:) h3(:) h4(:)]';

P = refine_zero_level_points( ...
    P, h, It, predictor, Pr.evaluation_chunk_size);

P(P(:, 1) < 0 | P(:, 1) > Pr.T | P(:, 2) < Pr.D(3) | P(:, 2) > Pr.D(4) | P(:, 3) < Pr.D(3) | P(:, 3) > Pr.D(4) | P(:, 4) < Pr.D(5) | P(:, 4) > Pr.D(6), :) = [];
