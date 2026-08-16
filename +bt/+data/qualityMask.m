function [keep, report] = qualityMask(T, cfg)
arguments
    T   table
    cfg struct = bt.io.defaultConfig()
end

n = height(T);

if ~ismember("brainPix", string(T.Properties.VariableNames))
    keep = true(n, 1);
    report = table(0, 0, 0, VariableNames=["degenerate" "maskFail" "dropped"]);
    return
end

degen = T.brainPix < cfg.minBrainPix;

[gi, ~] = findgroups(T.patient);
medPix  = splitapply(@median, T.brainPix, gi);
medPer  = medPix(gi);

maskFail = T.brainPix < cfg.minRelBrain * medPer & ...
           T.tumorFrac > cfg.maxTumorFrac & ~degen;
if isfield(cfg, "minTumorFrac")
    ambiguous = T.tumorFrac > 0 & T.tumorFrac < cfg.minTumorFrac;
else
    ambiguous = false(n, 1);
end
keep = ~(degen | maskFail | ambiguous);

report = table(nnz(degen), nnz(maskFail), nnz(ambiguous), nnz(~keep), ...
    VariableNames=["degenerate" "maskFail" "ambiguous" "dropped"]);
end