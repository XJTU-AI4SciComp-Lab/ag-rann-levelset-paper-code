function P = refine_intersection_2d(T, Pr, It)

if isfield(Pr, "slice_grid_size")
    n = Pr.slice_grid_size;
else
    n = 90;
end

x = linspace(Pr.r_x1, Pr.r_x2, n);
z = linspace(Pr.r_z1, Pr.r_z2, n);
p = linspace(Pr.r_p1, Pr.r_p2, n);
[xxx, zzz, ppp] = meshgrid(x, z, p);

query = [T * ones(size(xxx(:))), xxx(:), zzz(:), ppp(:)];
V = reshape(evaluate_network(query, Pr.W, Pr.b, Pr.Ur, ...
    Pr.atv, Pr.evaluation_chunk_size), n, n, n, 2);
V1 = sign(V(:, :, :, 1));
V2 = sign(V(:, :, :, 2));

I1 = V1 + cat(1, zeros(1, n, n), V1(1:end-1,:,:)) == 0 | ...
     V1 + cat(1, V1(2:end,:,:), zeros(1, n, n)) == 0 | ...
     V1 + cat(2, zeros(n, 1, n), V1(:,1:end-1,:)) == 0 | ...
     V1 + cat(2, V1(:,2:end,:), zeros(n, 1, n)) == 0 | ...
     V1 + cat(3, zeros(n, n, 1), V1(:,:,1:end-1)) == 0 | ...
     V1 + cat(3, V1(:,:,2:end), zeros(n, n, 1)) == 0;
I2 = V2 + cat(1, zeros(1, n, n), V2(1:end-1,:,:)) == 0 | ...
     V2 + cat(1, V2(2:end,:,:), zeros(1, n, n)) == 0 | ...
     V2 + cat(2, zeros(n, 1, n), V2(:,1:end-1,:)) == 0 | ...
     V2 + cat(2, V2(:,2:end,:), zeros(n, 1, n)) == 0 | ...
     V2 + cat(3, zeros(n, n, 1), V2(:,:,1:end-1)) == 0 | ...
     V2 + cat(3, V2(:,:,2:end), zeros(n, n, 1)) == 0;
I = I1 & I2;

P = [T * ones(size(xxx(I))) xxx(I) zzz(I) ppp(I)];

if isfield(Pr, 'ind1')
    [~, D] = knnsearch(Pr.pti1, P);
    I1 = D < sqrt(((Pr.T - 0) / Pr.nlf) ^ 2 + ((Pr.r_x2 - Pr.r_x1) / Pr.nlf) ^ 2 + ((Pr.r_p2 - Pr.r_p1) / Pr.nlf) ^ 2);
    [~, D] = knnsearch(Pr.pti2, P);
    I2 = D < sqrt(((Pr.T - 0) / Pr.nlf) ^ 2 + ((Pr.r_x2 - Pr.r_x1) / Pr.nlf) ^ 2 + ((Pr.r_p2 - Pr.r_p1) / Pr.nlf) ^ 2);
    P = P(I1 & I2, :);
end

h = [0, Pr.r_x2 - Pr.r_x1, Pr.r_z2 - Pr.r_z1, Pr.r_p2 - Pr.r_p1] / (n - 1);
[h1, h2, h3] = meshgrid([-h(2) 0 h(2)], [-h(3) 0 h(3)], [-h(4) 0 h(4)]);
h = [zeros(27, 1) h1(:) h2(:) h3(:)]';

predictor = @(points) evaluate_network( ...
    points, Pr.W, Pr.b, Pr.Ur, Pr.atv, ...
    Pr.evaluation_chunk_size);
P = refine_implicit_intersection( ...
    P, h, predictor, It, Pr.evaluation_chunk_size);
end
