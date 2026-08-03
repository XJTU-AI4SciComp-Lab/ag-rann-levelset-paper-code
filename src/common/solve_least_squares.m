function Ur = solve_least_squares(A, F, use_gpu, use_qr)
%SOLVE_LEAST_SQUARES Solve the linear output-layer fitting problem.

if nargin < 3
    use_gpu = false;
    use_qr = true;
end

if use_gpu && gpuDeviceCount > 0
    Ur = gpuArray(A) \ gpuArray(F);
else
    if use_qr
        opts.RECT = true;
        Ur = linsolve(A, F, opts);
    else
        Ur = A \ F;
    end
end
end
