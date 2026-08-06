function [sel, report] = matchSlicePosition(T, opts)
arguments
    T table
    opts.NBins (1,1) double  = 10
    opts.Ratio (1,1) double  = 1.0
    opts.Guard (1,1) double  = 3
    opts.Seed  (1,1) double  = 0
end

rng(opts.Seed, "twister");

isPos = T.tumorFrac > 0;
posIdx = find(isPos);

eligible = ~isPos;
for p = unique(T.patient(isPos))'
    inPat = (T.patient == p);
    tumZ  = T.sliceIdx(inPat & isPos);
    if isempty(tumZ), continue; end
    cand  = find(inPat & ~isPos);
    tooClose = arrayfun(@(z) any(abs(tumZ - z) < opts.Guard), T.sliceIdx(cand));
    eligible(cand(tooClose)) = false;
end

negIdx = find(eligible);

edges = linspace(0, 1, opts.NBins + 1);
posBin = discretize(T.relPos(posIdx), edges);
negBin = discretize(T.relPos(negIdx), edges);

chosen = [];
wanted = zeros(opts.NBins, 1);
got    = zeros(opts.NBins, 1);

for b = 1:opts.NBins
    wanted(b) = round(opts.Ratio * nnz(posBin == b));
    pool = negIdx(negBin == b);
    if isempty(pool), continue; end
    take = min(wanted(b), numel(pool));
    pool = pool(randperm(numel(pool), take));
    chosen = [chosen; pool];
    got(b) = take;
end

sel = false(height(T), 1);
sel(posIdx)  = true;
sel(chosen)  = true;

report = table((1:opts.NBins)', wanted, got, ...
    VariableNames=["bin" "negWanted" "negGot"]);

shortfall = sum(wanted - got);
fprintf("matchSlicePosition: %d positives, %d negatives", ...
    numel(posIdx), numel(chosen));
if shortfall > 0
    fprintf("  (short by %d; %d bins underfilled)", shortfall, nnz(got < wanted));
end
fprintf("\n");
end
