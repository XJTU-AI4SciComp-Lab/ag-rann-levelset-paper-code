function [GD1, GD2] = growth_derivative_part(x, GT, GV, GD1, GD2, I)

i2s = num2str(I, '%d');

switch I(1)
    case 1
        if ~(isfield(GD1, ['y' i2s(2)]) && isfield(GD1.(['y' i2s(2)]), ['x', i2s(3)]))
            if I(2) == 1
                if ~(isfield(GD1, 'y1') && isfield(GD1.y1, 'x0'))
                    GD1.y1.x0 = GD1.atv1(GT.y1);
                end
                GD1.y1.(['x', i2s(3)]) = GV.W1(I(3), :) .* GD1.y1.x0;
            else
                if ~(isfield(GD1, ['y' i2s(2)]) && isfield(GD1.(['y' i2s(2)]), 'x0'))
                    GD1.(['y' i2s(2)]).x0 = GD1.(['atv' i2s(2)])(GT.(['y' i2s(2)]));
                end
                T = [];
                for j = 1 : I(2) - 1
                    [GD1, GD2] = growth_derivative_part(x, GT, GV, GD1, GD2, [1 j I(3)]);
                    T = [T GD1.(['y' int2str(j)]).(['x' i2s(3)])];
                end
                GD1.(['y' i2s(2)]).(['x' i2s(3)]) = T * GV.(['W' i2s(2)]) .* GD1.(['y' i2s(2)]).x0 .* GV.atv0((x(:, I(3)) - GV.(['Xerr' i2s(2)])(I(3), :)) .* GV.(['H0' i2s(2)])(I(3), :)) + ...
                                                    GV.(['atv' i2s(2)])(GT.(['y' i2s(2)])) .* GD1.atv0((x(:, I(3)) - GV.(['Xerr' i2s(2)])(I(3), :)) .* GV.(['H0' i2s(2)])(I(3), :)) .* GV.(['H0' i2s(2)])(I(3), :); 
                for s = 1 : size(x, 2)
                    if s ~= I(3)
                        GD1.(['y' i2s(2)]).(['x' i2s(3)]) = GD1.(['y' i2s(2)]).(['x' i2s(3)]) .* GV.atv0((x(:, s) - GV.(['Xerr' i2s(2)])(s, :)) .* GV.(['H0' i2s(2)])(s, :));
                    end
                end
            end
        end

    case 2
        if ~(isfield(GD2, ['y' i2s(2)]) && isfield(GD2.(['y' i2s(2)]), ['x', i2s(3) 'x', i2s(4)]))
            if I(2) == 1
                if ~(isfield(GD2, 'y1') && isfield(GD2.y1, 'x0'))
                    GD2.y1.x0 = GD2.atv1(GT.y1);
                end
                GD2.y1.(['x', i2s(3) 'x', i2s(4)]) = GV.W1(I(3), :) .* GV.W1(I(4), :) .* GD2.y1.x0;
            else
                if ~(isfield(GD1, ['y' i2s(2)]) && isfield(GD1.(['y' i2s(2)]), 'x0'))
                    GD1.(['y' i2s(2)]).x0 = GD1.(['atv' i2s(2)])(GT.(['y' i2s(2)]));
                end
                if ~(isfield(GD2, ['y' i2s(2)]) && isfield(GD2.(['y' i2s(2)]), 'x0'))
                    GD2.(['y' i2s(2)]).x0 = GD2.(['atv' i2s(2)])(GT.(['y' i2s(2)]));
                end
                if I(3) == I(4)
                    T1 = []; 
                    T2 = [];
                    for j = 1 : I(2) - 1
                        [GD1, GD2] = growth_derivative_part(x, GT, GV, GD1, GD2, [1 j I(3)]);
                        [GD1, GD2] = growth_derivative_part(x, GT, GV, GD1, GD2, [2 j I(3) I(3)]);
                        T1 = [T1 GD1.(['y' int2str(j)]).(['x' i2s(3)])];
                        T2 = [T2 GD2.(['y' int2str(j)]).(['x' i2s(3) 'x' i2s(3)])];
                    end
                    GD2.(['y' i2s(2)]).(['x' i2s(3) 'x' i2s(3)]) = (T1 * GV.(['W' i2s(2)]) .* (T1 * GV.(['W' i2s(2)])) .* GD2.(['y' i2s(2)]).x0 + ...
                                                                    T2 * GV.(['W' i2s(2)]) .* GD1.(['y' i2s(2)]).x0) .* GV.atv0((x(:, I(4)) - GV.(['Xerr' i2s(2)])(I(4), :)) .* GV.(['H0' i2s(2)])(I(4), :)) + ...
                                                                   T1 * GV.(['W' i2s(2)]) .* GD1.(['y' i2s(2)]).x0 .* 2 .* GD1.atv0((x(:, I(4)) - GV.(['Xerr' i2s(2)])(I(4), :)) .* GV.(['H0' i2s(2)])(I(4), :)) .* GV.(['H0' i2s(2)])(I(4), :) + ...
                                                                   GV.(['atv' i2s(2)])(GT.(['y' i2s(2)])) .* GD2.atv0((x(:, I(4)) - GV.(['Xerr' i2s(2)])(I(4), :)) .* GV.(['H0' i2s(2)])(I(4), :)) .* GV.(['H0' i2s(2)])(I(4), :) .^ 2; 
                    for s = 1 : size(x, 2)
                        if s ~= I(4)
                            GD2.(['y' i2s(2)]).(['x' i2s(3) 'x' i2s(3)]) = GD2.(['y' i2s(2)]).(['x' i2s(3) 'x' i2s(3)]) .* GV.atv0((x(:, s) - GV.(['Xerr' i2s(2)])(s, :)) .* GV.(['H0' i2s(2)])(s, :));
                        end
                    end
                else
                    T1 = []; 
                    T2 = [];
                    T3 = [];
                    for j = 1 : I(2) - 1
                        [GD1, GD2] = growth_derivative_part(x, GT, GV, GD1, GD2, [1 j I(3)]);
                        [GD1, GD2] = growth_derivative_part(x, GT, GV, GD1, GD2, [1 j I(4)]);
                        [GD1, GD2] = growth_derivative_part(x, GT, GV, GD1, GD2, [2 j I(3) I(4)]);
                        T1 = [T1 GD1.(['y' int2str(j)]).(['x' i2s(3)])];
                        T2 = [T2 GD1.(['y' int2str(j)]).(['x' i2s(4)])];
                        T3 = [T3 GD2.(['y' int2str(j)]).(['x' i2s(3) 'x' i2s(4)])];
                    end
                    GD2.(['y' i2s(2)]).(['x' i2s(3) 'x' i2s(4)]) = (T1 * GV.(['W' i2s(2)]) .* (T2 * GV.(['W' i2s(2)])) .* GD2.(['y' i2s(2)]).x0 + ...
                                                                    T3 * GV.(['W' i2s(2)]) .* GD1.(['y' i2s(2)]).x0) .* GV.atv0((x(:, I(4)) - GV.(['Xerr' i2s(2)])(I(4), :)) .* GV.(['H0' i2s(2)])(I(4), :)) .* GV.atv0((x(:, I(3)) - GV.(['Xerr' i2s(2)])(I(3), :)) .* GV.(['H0' i2s(2)])(I(3), :)) + ...
                                                                   T2 * GV.(['W' i2s(2)]) .* GD1.(['y' i2s(2)]).x0 .* GD1.atv0((x(:, I(3)) - GV.(['Xerr' i2s(2)])(I(3), :)) .* GV.(['H0' i2s(2)])(I(3), :)) .* GV.(['H0' i2s(2)])(I(3), :) .* GV.atv0((x(:, I(4)) - GV.(['Xerr' i2s(2)])(I(4), :)) .* GV.(['H0' i2s(2)])(I(4), :)) + ...
                                                                    T1 * GV.(['W' i2s(2)]) .* GD1.(['y' i2s(2)]).x0 .* GD1.atv0((x(:, I(4)) - GV.(['Xerr' i2s(2)])(I(4), :)) .* GV.(['H0' i2s(2)])(I(4), :)) .* GV.(['H0' i2s(2)])(I(4), :) .* GV.atv0((x(:, I(3)) - GV.(['Xerr' i2s(2)])(I(3), :)) .* GV.(['H0' i2s(2)])(I(3), :)) + ...
                                                                   GV.(['atv' i2s(2)])(GT.(['y' i2s(2)])) .* GD1.atv0((x(:, I(4)) - GV.(['Xerr' i2s(2)])(I(4), :)) .* GV.(['H0' i2s(2)])(I(4), :)) .* GV.(['H0' i2s(2)])(I(4), :) .* GD1.atv0((x(:, I(3)) - GV.(['Xerr' i2s(2)])(I(3), :)) .* GV.(['H0' i2s(2)])(I(3), :)) .* GV.(['H0' i2s(2)])(I(3), :); 
                    for s = 1 : size(x, 2)
                        if s ~= I(4) && s ~= I(3)
                            GD2.(['y' i2s(2)]).(['x' i2s(3) 'x' i2s(4)]) = GD2.(['y' i2s(2)]).(['x' i2s(3) 'x' i2s(4)]) .* GV.atv0((x(:, s) - GV.(['Xerr' i2s(2)])(s, :)) .* GV.(['H0' i2s(2)])(s, :));
                        end
                    end
                end
            end
        end
end
