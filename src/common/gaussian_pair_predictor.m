function [predictor, on_gpu] = gaussian_pair_predictor(Pr, cpu_predictor)
%GAUSSIAN_PAIR_PREDICTOR Optional CUDA acceleration of joint extraction.
% The kernel uses five input coordinates and 4000 Gaussian units. Pad the
% smaller network with zero weights and a zero-valued first coordinate.
predictor = cpu_predictor;
on_gpu = false;
if ~exist("canUseGPU", "file") || ~canUseGPU || ...
        size(Pr.W,2) > 4000 || ~ismember(size(Pr.W,1), [4,5])
    return
end
try
    ptx = fullfile(fileparts(mfilename("fullpath")), "gaussian_pair.ptx");
    kernel = parallel.gpu.CUDAKernel(ptx, ...
        'double *, const double *, const double *, int', 'predict');
    kernel.ThreadBlockSize = [128 1 1];
    data = zeros(8,4000);
    data(6-size(Pr.W,1):8,1:size(Pr.W,2)) = ...
        [Pr.W; reshape(Pr.b,1,[]); Pr.Ur.'];
    weights = gpuArray(data);
    % Force a launch here so an unsupported PTX target can fall back.
    probe = zeros(1,size(Pr.W,1));
    assert(max(abs(evaluate(probe) - cpu_predictor(probe))) < 1e-7);
    predictor = @evaluate;
    on_gpu = true;
catch err
    warning("agrann:CPUFallback", "Using CPU extraction. %s", err.message);
end

    function values = evaluate(X)
        if size(X,2) == 4
            X = [zeros(size(X,1),1), X];
        end
        values = zeros(size(X,1),2);
        for first = 1:65536:size(X,1)
            rows = first:min(first+65535,size(X,1));
            n = numel(rows);
            kernel.GridSize = [ceil(n/128) 1 1];
            values(rows,:) = gather(feval(kernel, gpuArray.zeros(n,2,'double'), ...
                gpuArray(X(rows,:)), weights, int32(n)));
        end
    end
end
