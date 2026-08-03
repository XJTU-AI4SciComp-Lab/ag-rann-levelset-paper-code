function reproduce_zero_level_refinement(output_dir)
%REPRODUCE_ZERO_LEVEL_REFINEMENT Reproduce the refinement sequence.

if nargin < 1
    experiment_dir = fileparts(mfilename("fullpath"));
    repo_root = fileparts(fileparts(experiment_dir));
    output_dir = fullfile(repo_root, "figures", "generated", "method");
end
if ~isfolder(output_dir)
    mkdir(output_dir);
end

close all

n = 50;
It = 5;
number = 1;

left = -0.1;
right = 1.1;
D = [0, 1];
f = @(x) sin(pi*x);

T = linspace(D(1), D(2), 1000);
x = linspace(left, right, n);
y = linspace(left, right, n);
[xx, yy] = meshgrid(x, y);

V = sign(reshape(f(xx) - yy, n, n));

I = V + cat(1, zeros(1, n), V(1:end-1,:)) == 0 | ...
    V + cat(1, V(2:end,:), zeros(1, n)) == 0 | ...
    V + cat(2, zeros(n, 1), V(:,1:end-1)) == 0 | ...
    V + cat(2, V(:,2:end), zeros(n, 1)) == 0;

P = [xx(I) yy(I)];
figure('Position', [20 20 500 500]);
hold on 
plot(T, f(T))
axis([left, right, left, right])
axis square
scatter(P(:, 1), P(:, 2), 'filled', SizeData=10)
print(gcf, fullfile(output_dir, ...
    sprintf("LevelSet_%d.eps", number)), "-depsc");
number = number + 1;

h = [right - left, right - left] / (n - 1);
[h1, h2] = meshgrid([-h(1) 0 h(1)], [-h(2) 0 h(2)]);
h = [h1(:) h2(:)]';

for i = 1 : It
    n = size(P, 1);
    P = reshape(P, n, 1, 2);
    h = h / 2;
    
    P_new = zeros(n, 9, 2);
    for j = 1 : 2
        P_new(:, :, j) = h(j, :) + P(:, :, j);
    end

    P_new = reshape(P_new, n*9, 2);

    V_new = abs(reshape(f(P_new(:, 1)) - P_new(:, 2), n, 9));
    
    [~, I] = min(V_new .^ 2, [], 2);
    I = (I - 1) * n + (1 : n)';

    P = unique(P_new(I, :), "rows");
    figure('Position', [20 20 500 500]);
    hold on 
    plot(T, f(T), LineWidth=2)
    axis([left, right, left, right])
    axis square
    scatter(P(:, 1), P(:, 2), 'filled', SizeData=10)
    print(gcf, fullfile(output_dir, ...
        sprintf("LevelSet_%d.eps", number)), "-depsc");
    number = number + 1;
end
end
