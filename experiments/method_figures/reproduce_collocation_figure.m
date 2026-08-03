function reproduce_collocation_figure(output_file)
%REPRODUCE_COLLOCATION_FIGURE Reproduce the paper collocation schematic.

if nargin < 1
    experiment_dir = fileparts(mfilename("fullpath"));
    repo_root = fileparts(fileparts(experiment_dir));
    output_file = fullfile(repo_root, "figures", "generated", ...
        "method", "collocationpoints.eps");
end

output_dir = fileparts(output_file);
if ~isfolder(output_dir)
    mkdir(output_dir);
end

close all

rng(1)

D = [0, 1, 0, 1];
f = @(x) sin(pi * x);

P = normrnd(0.5, 0.5, [10000, 2]);

figure('Units','centimeter','Position',[10 10 50 13])

subplot(1, 3, 1)
hold on
box on
axis square
axis([-1.5, 2.5, -1.5, 2.5])
scatter(P(:, 1), P(:, 2), 10, 'k', '.')
plot([D(1) D(2) D(2) D(1) D(1)], [D(3) D(3) D(4) D(4) D(3)], Color='r', LineWidth=2)
D = D + [-0.1, 0.1 -0.1 0.1];
plot([D(1) D(2) D(2) D(1) D(1)], [D(3) D(3) D(4) D(4) D(3)], Color='b', LineWidth=2)
legend('normal points', 'target domain', 'computational domain')


subplot(1, 3, 2)
hold on
axis square
axis([-0.4, 1.4, -0.4, 1.4])
x = linspace(D(1), D(2), 1000);
y = f(x);
y(y<-0.1) = nan;
plot(x, y, Color='k', LineWidth=2)
y = 0.95 - 3.5*(x - 0.5) .^ 2;
y(y<-0.1) = nan;
plot(x, y, Color='g', LineWidth=2)
D = [0, 1, 0, 1];
plot([D(1) D(2) D(2) D(1) D(1)], [D(3) D(3) D(4) D(4) D(3)], Color='r', LineWidth=2)
D = D + [-0.1, 0.1 -0.1 0.1];
plot([D(1) D(2) D(2) D(1) D(1)], [D(3) D(3) D(4) D(4) D(3)], Color='b', LineWidth=2)
legend('exact zero level set', 'numerical zero level set')


subplot(1, 3, 3)
hold on
axis square
axis([-0.4, 1.4, -0.4, 1.4])
plot([D(1) D(2) D(2) D(1) D(1)], [D(3) D(3) D(4) D(4) D(3)], Color='b', LineWidth=2)
y = f(x);
y(y<-0.1) = nan;
plot(x, y, Color='k', LineWidth=2)
y = 0.95 - 3.5*(x - 0.5) .^ 2;
y(y<-0.1) = nan;
plot(x, y, Color='g', LineWidth=2)

[X, Y] = meshgrid(linspace(D(1), D(2), 40));
a1 = scatter(X(:), Y(:), 3, 'k', '+');

E_I = 0.2;
y = 0.95 - 3.5*(x - 0.5) .^ 2;
a2 = fill([x, fliplr(x)], [min(max(y - E_I, -0.1), 1.1), min(max(fliplr(y + E_I), -0.1), 1.1)], 'r', 'EdgeColor', 'none', 'FaceAlpha', 0.2);

X(0.95 - 3.5*(X - 0.5) .^ 2 + E_I < Y) = nan;
Y(0.95 - 3.5*(X - 0.5) .^ 2 + E_I < Y) = nan;
X(0.95 - 3.5*(X - 0.5) .^ 2 - E_I > Y) = nan;
Y(0.95 - 3.5*(X - 0.5) .^ 2 - E_I > Y) = nan;

a3 = scatter(X(:), Y(:), 20, 'k', 'd', 'MarkerFaceAlpha', 0);


legend([a1, a2, a3], {'uniform samples', 'collocation set', 'collocation points'})

exportgraphics(gcf, output_file, "ContentType", "vector");
end
