function weights = sample_anisotropic_weights(bounds, count)
%SAMPLE_ANISOTROPIC_WEIGHTS Sample one independent range per coordinate.

bounds = reshape(bounds, [], 1);
validateattributes(bounds, {'numeric'}, ...
    {'vector', 'real', 'finite', 'nonnegative'});
validateattributes(count, {'numeric'}, ...
    {'scalar', 'integer', 'positive'});

weights = zeros(numel(bounds), count);
for dimension = 1:numel(bounds)
    weights(dimension, :) = unifrnd( ...
        -bounds(dimension), bounds(dimension), 1, count);
end
end
