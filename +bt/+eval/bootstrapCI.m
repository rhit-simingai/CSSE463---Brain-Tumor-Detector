function [lo, hi, dist] = bootstrapCI(fn, yTrue, scores, patient, opts)
arguments
    fn      function_handle
    yTrue   (:,1) categorical
    scores  double
    patient (:,1) string
    opts.N     (1,1) double = 2000
    opts.Alpha (1,1) double = 0.05
    opts.Seed  (1,1) double = 0
end

rng(opts.Seed, "twister");

[gi, uPat] = findgroups(patient);
nPat = numel(uPat);
idxByPat = accumarray(gi, (1:numel(gi))', [nPat 1], @(v) {v});

dist = nan(opts.N, 1);
for b = 1:opts.N
    pick = randi(nPat, nPat, 1);
    rows = vertcat(idxByPat{pick});
    if numel(unique(yTrue(rows))) < 2
        continue
    end
    try
        dist(b) = fn(yTrue(rows), scores(rows, :));
    catch
        dist(b) = NaN;
    end
end

dist = dist(~isnan(dist));
if isempty(dist)
    lo = NaN; hi = NaN; return
end

lo = prctile(dist, 100 * opts.Alpha / 2);
hi = prctile(dist, 100 * (1 - opts.Alpha / 2));
end