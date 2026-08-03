function signature = graphics_signature
%GRAPHICS_SIGNATURE Build a deterministic numeric signature of open figures.

objects = findall(groot, "-property", "XData");
keep = false(size(objects));
for index = 1:numel(objects)
    parent_figure = ancestor(objects(index), "figure");
    keep(index) = isempty(parent_figure) || ...
        ~strcmp(parent_figure.Tag, "error_analysis");
end
objects = objects(keep);
signature = zeros(numel(objects), 10);
for index = 1:numel(objects)
    x = get(objects(index), "XData");
    y = get(objects(index), "YData");
    if isprop(objects(index), "ZData")
        z = get(objects(index), "ZData");
    else
        z = [];
    end
    signature(index, :) = [ ...
        numel(x), sum(x(:), "omitnan"), sum(abs(x(:)), "omitnan"), ...
        numel(y), sum(y(:), "omitnan"), sum(abs(y(:)), "omitnan"), ...
        numel(z), sum(z(:), "omitnan"), sum(abs(z(:)), "omitnan"), ...
        sum(isnan([x(:); y(:); z(:)]))];
end
signature = sortrows(signature);
end
