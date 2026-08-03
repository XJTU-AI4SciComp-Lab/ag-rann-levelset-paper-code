function [GT, GV] = compute_growth_derivatives(x, i, GT, GV)

i2s = @(x) int2str(x);

if i == 1
    GT.y1 = x * GV.W1 + GV.b1;
    GV.y1 = GV.atv1(GT.y1);
else
    T = [];
    for j = 1 : i - 1
        T = [T GV.(['y' i2s(j)])];
    end
    GT.(['y' i2s(i)]) = T * GV.(['W' i2s(i)]) + GV.(['b' i2s(i)]);
    GV.(['y' i2s(i)]) = GV.(['atv' i2s(i)])(GT.(['y' i2s(i)]));
    for j = 1 : size(x, 2)
        GV.(['y' i2s(i)]) = GV.(['y' i2s(i)]) .* GV.atv0((x(:, j) - GV.(['Xerr' i2s(i)])(j, :)) .* GV.(['H0' i2s(i)])(j, :));
    end
end
