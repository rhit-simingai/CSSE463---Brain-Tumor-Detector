function [sel, report] = matchSlicePosition(T, opts)
arguments
    T table
    opts.NBins   (1,1) double  = 10
    opts.Ratio   (1,1) double  = 1.0
    opts.Guard   (1,1) double  = 3
    opts.Seed    (1,1) double  = 0
    opts.Verbose (1,1) logical = false
end

rng(opts.Seed, "twister");

isPos    = T.tumorFrac > 0;
eligible = ~isPos;

for p = unique(T.patient(isPos))'
    inPat = (T.patient == p);
    tumZ  = T.sliceIdx(inPat & isPos);
    if isempty(tumZ), continue; end
    cand     = find(inPat & ~isPos);
    tooClose = arrayfun(@(z) any(abs(tumZ - z) < opts.Guard), T.sliceIdx(cand));
    eligible(cand(tooClose)) = false;
end

posIdx = find(isPos);
negIdx = find(eligible);

edges  = linspace(0, 1, opts.NBins + 1);
posBin = discretize(T.relPos(posIdx), edges);
negBin = discretize(T.relPos(negIdx), edges);

chosenP = [];
chosenN = [];
ap = zeros(opts.NBins, 1);  an = zeros(opts.NBins, 1);
kp = zeros(opts.NBins, 1);  kn = zeros(opts.NBins, 1);

for b = 1:opts.NBins
    pPool = posIdx(posBin == b);
    nPool = negIdx(negBin == b);
    ap(b) = numel(pPool);
    an(b) = numel(nPool);

    takeP = min(numel(pPool), floor(numel(nPool) / opts.Ratio));
    takeN = min(numel(nPool), round(opts.Ratio * takeP));

    if takeP > 0
        chosenP = [chosenP; pPool(randperm(numel(pPool), takeP))];
    end
    if takeN > 0
        chosenN = [chosenN; nPool(randperm(numel(nPool), takeN))];
    end
    kp(b) = takeP;
    kn(b) = takeN;
end

sel = false(height(T), 1);
sel(chosenP) = true;
sel(chosenN) = true;

report = table((1:opts.NBins)', ap, an, kp, kn, ...
    VariableNames = ["bin" "posAvail" "negAvail" "posKept" "negKept"]);

if opts.Verbose
    fprintf("matchSlicePosition: %d/%d positives, %d/%d negatives kept\n", ...
        sum(kp), numel(posIdx), sum(kn), numel(negIdx));
end
end