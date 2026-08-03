function Pr = record_sketching_stage(Pr, diagnostics, stage)
%RECORD_SKETCHING_STAGE Store and report one row-compression solve.

diagnostics.stage = string(stage);
if ~isfield(Pr.sketching, "stages")
    Pr.sketching.stages = diagnostics;
else
    Pr.sketching.stages(end + 1) = diagnostics;
end
fprintf( ...
    "sketching %s: %d -> %d rows, %d source rows per sketch\n", ...
    stage, diagnostics.original_row_count, ...
    diagnostics.sketched_row_count, diagnostics.rows_per_sketch);
end
