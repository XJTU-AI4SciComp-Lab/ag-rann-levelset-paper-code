function grid = build_mesh(Pr)
%BUILD_MESH Store only the axes. Time runs fastest in the interior block.
n = Pr.nlf;
grid.n = n;
grid.t = linspace(0, Pr.T, n)';
grid.x = linspace(Pr.r_x1, Pr.r_x2, n)';
grid.p = linspace(Pr.r_p1, Pr.r_p2, n)';
grid.interior = n^5;
grid.count = n^5 + n^4;
end
