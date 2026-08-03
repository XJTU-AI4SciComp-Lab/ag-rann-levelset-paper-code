function [atv, diff1_atv, diff2_atv] = wavelet_basis(I)

if nargin < 1
    I = 1;
end

switch I
    case -1
        atv = @(t)ones(size(t));
        diff1_atv = @(t)zeros(size(t));
        diff2_atv = @(t)zeros(size(t));
    case 0
        atv = @(t) exp(-t .^ 2 / 2);
        diff1_atv = @(t) - t .* exp(-t .^ 2 / 2);
        diff2_atv = @(t)(t .^ 2 .* exp(-t .^ 2 / 2) - exp(-t .^ 2 / 2));
    case 1
        atv = @(t) t / sqrt(2 * pi) .* exp(-t .^ 2 / 2);
        diff1_atv = @(t) (exp(-t .^ 2 / 2) - t .^ 2 .* exp(-t .^ 2 / 2)) / sqrt(2 * pi);
        diff2_atv = @(t)(t .^ 3 .* exp(-t .^ 2 / 2) - 3 * t .* exp(-t .^ 2 / 2)) / sqrt(2 * pi);
    case 2
        atv = @(t) cos(1.75 * t) .* exp(-t .^ 2 / 2);
        diff1_atv = @(t) - (7 * sin((7 * t) / 4) .* exp(-t .^ 2 / 2)) / 4 - t .* cos((7 * t) / 4) .* exp(-t .^ 2 / 2);
        diff2_atv = @(t) t.^2.*cos((7*t)/4).*exp(-t.^2/2) - (65*cos((7*t)/4).*exp(-t.^2/2))/16 + (7*t.*sin((7*t)/4).*exp(-t.^2/2))/2;
    case 3
        atv = @(t) 2 / sqrt(3) * pi ^ (-0.25) * (1 - t .^ 2) .* exp(-t .^ 2 / 2);
        diff1_atv = @(t) t .* exp(-t .^ 2 / 2) .* (t .^ 2 - 1) - 2 * t .* exp(-t .^ 2 / 2);
        diff2_atv = @(t) 2 / sqrt(3) * pi ^ (-0.25) * (exp(-t.^2/2).*(t.^2 - 1) - 2*exp(-t.^2/2) + 4*t.^2.*exp(-t.^2/2) - t.^2.*exp(-t.^2/2).*(t.^2 - 1));
end

end
