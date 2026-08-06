function [fold, info] = groupedPartition(patient, class, opts)
arguments
    patient   (:,1) string
    class     (:,1) categorical
    opts.K    (1,1) double {mustBeInteger, mustBePositive} = 5
    opts.Seed (1,1) double {mustBeInteger} = 0
end

n = numel(patient);
if numel(class) ~= n
    error("bt:data:sizeMismatch", ...
        "patient (%d) and class (%d) must have the same number of rows.", ...
        n, numel(class));
end

[uPat, ~, gidx] = unique(patient, "stable");
nPat = numel(uPat);

allCats  = string(categories(class));
domClass = strings(nPat, 1);
nSlice   = zeros(nPat, 1);

for i = 1:nPat
    sel       = (gidx == i);
    nSlice(i) = nnz(sel);
    counts    = countcats(class(sel));
    [~, k]    = max(counts);
    domClass(i) = allCats(k);
end

if nPat < opts.K
    error("bt:data:tooFewPatients", ...
        "%d patients cannot be split into %d folds.", nPat, opts.K);
end

rng(opts.Seed, "twister");

patFold  = zeros(nPat, 1);
totLoad  = zeros(opts.K, 1);

for c = allCats'
    idx = find(domClass == c);
    if isempty(idx), continue; end
    idx = idx(randperm(numel(idx)));
    [~, ord] = sort(nSlice(idx), "descend");
    idx = idx(ord);

    clsLoad = zeros(opts.K, 1);
    for j = 1:numel(idx)
        [~, f] = min(clsLoad + 1e-6 * totLoad);
        patFold(idx(j)) = f;
        clsLoad(f) = clsLoad(f) + nSlice(idx(j));
        totLoad(f) = totLoad(f) + nSlice(idx(j));
    end
end

fold = patFold(gidx);

spans = accumarray(gidx, fold, [nPat 1], @(x) numel(unique(x)));
if any(spans ~= 1)
    bad = uPat(spans ~= 1);
    error("bt:data:patientLeak", ...
        "%d patient(s) assigned to more than one fold, first: %s", ...
        numel(bad), bad(1));
end
if any(fold < 1 | fold > opts.K)
    error("bt:data:badFoldIndex", "Fold indices fell outside 1..%d.", opts.K);
end
if numel(unique(fold)) < opts.K
    warning("bt:data:emptyFold", ...
        "Only %d of %d folds received data.", numel(unique(fold)), opts.K);
end

info = table('Size', [opts.K, 3 + numel(allCats)], ...
    'VariableTypes', [repmat("double", 1, 3 + numel(allCats))], ...
    'VariableNames', ["fold" "nPatients" "nSlices" allCats']);

for f = 1:opts.K
    selP = (patFold == f);
    selS = (fold == f);
    info.fold(f)      = f;
    info.nPatients(f) = nnz(selP);
    info.nSlices(f)   = nnz(selS);
    for c = allCats'
        info.(c)(f) = nnz(selS & class == c);
    end
end
end
