function Pr = record_solve_stage_time(Pr, stage, seconds)
%RECORD_SOLVE_STAGE_TIME Store one plot-free least-squares stage duration.

validateattributes(seconds, {'numeric'}, ...
    {'scalar', 'real', 'finite', 'nonnegative'});
entry = struct("stage", string(stage), "seconds", seconds);
if ~isfield(Pr, "timing")
    Pr.timing = struct( ...
        "stages", entry, ...
        "total_solve_seconds", seconds);
else
    Pr.timing.stages(end + 1) = entry;
    Pr.timing.total_solve_seconds = ...
        Pr.timing.total_solve_seconds + seconds;
end
fprintf("solve stage %s: %.6f seconds\n", string(stage), seconds);
end
