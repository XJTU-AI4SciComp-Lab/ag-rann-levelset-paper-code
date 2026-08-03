function merged = merge_structs(base, overrides)
%MERGE_STRUCTS Recursively merge scalar structures.

merged = base;
if isempty(overrides)
    return
end

names = fieldnames(overrides);
for index = 1:numel(names)
    name = names{index};
    value = overrides.(name);
    if isfield(merged, name) && isstruct(merged.(name)) && isstruct(value)
        merged.(name) = merge_structs(merged.(name), value);
    else
        merged.(name) = value;
    end
end
end
