function [lo, hi, dist] = bootstrapCI(fn, yTrue, scores, patient, opts)
arguments
    fn      function_handle
    yTrue   (:,1) categorical
    scores  double
    patient (:,1) string
    opts.N               (1,1) double = 2000
    opts.Alpha           (1,1) double = 0.05
    opts.Seed            (1,1) double = 0
    opts.RequireClasses  (1,1) double = 0
end

if size(scores, 1) ~= numel(yTrue) || numel(patient) ~= numel(yTrue)
    error("bt:eval:sizeMismatch", ...
        "yTrue %d, scores %d rows, patient %d.", ...
        numel(yTrue), size(scores,1), numel(patient));
end

req = opts.RequireClasses;
if req <= 0
    req = numel(unique(yTrue));
end

rng(opts.Seed, "twister");

[gi, uPat] = findgroups(patient);
nPat = numel(uPat);
idxByPat = cell(nPat, 1);
for i = 1:nPat
    idxByPat{i} = find(gi == i);
end

dist    = nan(opts.N, 1);
skipped = 0;

for b = 1:opts.N
    pick = randi(nPat, nPat, 1);
    rows = vertcat(idxByPat{pick});

    if numel(unique(yTrue(rows))) < req
        skipped = skipped + 1;
        continue
    end
    try
        v = fn(yTrue(rows), scores(rows, :));
        if isscalar(v) && isfinite(v)
            dist(b) = v;
        end
    catch
        skipped = skipped + 1;
    end
end

dist = dist(~isnan(dist));

if skipped > 0.10 * opts.N
    warning("bt:eval:manySkipped", ...
        "%d of %d bootstrap resamples were skipped; the interval may be biased.", ...
        skipped, opts.N);
end

if isempty(dist)
    lo = NaN; hi = NaN; return
end

lo = prctile(dist, 100 * opts.Alpha / 2);
hi = prctile(dist, 100 * (1 - opts.Alpha / 2));
end