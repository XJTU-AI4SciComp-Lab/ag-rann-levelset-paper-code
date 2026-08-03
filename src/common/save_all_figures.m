function files = save_all_figures(output_dir, prefix, format)
%SAVE_ALL_FIGURES Save open figures in creation order.

if nargin < 3 || strlength(string(format)) == 0
    format = "eps";
end

if ~isfolder(output_dir)
    mkdir(output_dir);
end

figures = findall(groot, "Type", "figure");
if isempty(figures)
    files = strings(0, 1);
    return
end

[~, order] = sort([figures.Number]);
figures = figures(order);
files = strings(numel(figures), 1);

for index = 1:numel(figures)
    filename = sprintf("%s_%02d.%s", prefix, index, format);
    files(index) = fullfile(output_dir, filename);
    switch lower(string(format))
        case "eps"
            print(figures(index), files(index), "-depsc");
        case "pdf"
            exportgraphics(figures(index), files(index), "ContentType", "vector");
        case "png"
            exportgraphics(figures(index), files(index), "Resolution", 300);
        otherwise
            error("agrann:UnsupportedFigureFormat", ...
                "Unsupported figure format: %s", format);
    end
end
end
