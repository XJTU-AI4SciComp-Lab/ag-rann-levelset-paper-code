function Pr = activation(Pr)
%ACTIVATION Attach the Gaussian activation and analytical derivatives.
%
% Every paper experiment uses rho(x) = exp(-x^2/2). Explicit derivatives
% remove an unnecessary Symbolic Math Toolbox dependency.

if isfield(Pr, "activation_name")
    activation_name = lower(string(Pr.activation_name));
else
    activation_name = "gaussian";
end

switch activation_name
    case "gaussian"
        Pr.atv = @(x) exp(-x .^ 2 / 2);
        Pr.diff1_atv = @(x) -x .* exp(-x .^ 2 / 2);
        Pr.diff2_atv = @(x) (x .^ 2 - 1) .* exp(-x .^ 2 / 2);
    otherwise
        error("agrann:UnsupportedActivation", ...
            "Unsupported activation '%s'. The paper experiments use 'gaussian'.", ...
            activation_name);
end
end
