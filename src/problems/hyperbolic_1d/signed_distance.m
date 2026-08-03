function z = signed_distance(Pr)

switch Pr.i
    case 2
        z = closed_graph_signed_distance( ...
            Pr.ptbx, Pr.ptbp, -1, 1);
        
    case 3
        z = closed_graph_signed_distance( ...
            Pr.ptbx, Pr.ptbp, 1, 0);

    case 5
        S = sign(Pr.ptbp - Pr.u0(Pr.ptbx, Pr.coeff));
        x1 = linspace(-5, 5, 1000);
        y2 = linspace(0, 1, 102);
        n = numel(x1) + numel(y2) - 2;
        y1 = Pr.u0(x1, eps);
        x2 = Pr.coeff * log((1 - y2(2 : end - 1)) ./ y2(2 : end - 1));
        pt_x = repmat([x1 x2], numel(Pr.ptbx), 1); 
        pt_y = repmat([y1 y2(2 : end - 1)], numel(Pr.ptbp), 1);
        x = repmat(Pr.ptbx, 1, n);
        p = repmat(Pr.ptbp, 1, n);
        z = min(sqrt((pt_x - x) .^ 2 + (pt_y - p) .^ 2), [], 2) .* S;

end
end

function values = closed_graph_signed_distance( ...
    x, p, left_value, right_value)
% Distance to the two horizontal branches and the line x = 0.
distance_left = hypot(max(x, 0), p - left_value);
distance_right = hypot(min(x, 0), p - right_value);
distance_jump = abs(x);

magnitude = min([ ...
    distance_left, distance_right, distance_jump], [], 2);
reference_value = left_value * ones(size(x));
reference_value(x >= 0) = right_value;
orientation = sign(p - reference_value);
orientation(orientation == 0) = 1;
values = magnitude .* orientation;
end
