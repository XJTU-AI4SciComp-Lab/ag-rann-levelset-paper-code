function [number, spacetime_points] = plot_results(Pr, mid_time, number)
%PLOT_RESULTS Extract and draw the paper solution manifolds.

iterations = Pr.zero_level_iterations;
P0 = refine_intersection_3d(Pr, iterations);
spacetime_points = P0;
P1 = refine_intersection_2d(0, Pr, iterations);
P2 = refine_intersection_2d(mid_time, Pr, iterations);
P3 = refine_intersection_2d(Pr.T, Pr, iterations);

figure
scatter(P1(:, 2), P1(:, 3), 10, "filled")
axis(Pr.D(3:6))

figure
scatter(P2(:, 2), P2(:, 3), 10, "filled")
axis(Pr.D(3:6))

figure
scatter(P3(:, 2), P3(:, 3), 10, "filled")
axis(Pr.D(3:6))

figure
scatter3(P0(:, 2), P0(:, 3), P0(:, 1), 20, P0(:, 3), "filled")
axis(Pr.D([3, 4, 5, 6, 1, 2]))

figure
scatter(P1(:, 2), P1(:, 4), 10, "filled")
axis(Pr.D([3, 4, 7, 8]))

figure
scatter(P2(:, 2), P2(:, 4), 10, "filled")
axis(Pr.D([3, 4, 7, 8]))

figure
scatter(P3(:, 2), P3(:, 4), 10, "filled")
axis(Pr.D([3, 4, 7, 8]))

figure
scatter3(P0(:, 2), P0(:, 4), P0(:, 1), 20, P0(:, 4), "filled")
axis(Pr.D([3, 4, 7, 8, 1, 2]))

number = number + 8;
end
