function [sel, report] = matchSlicePosition(T, opts)
%MATCHSLICEPOSITION Select stage 1 negatives matched to positives on relPos.
%
%   [sel, report] = bt.data.matchSlicePosition(T)
%
%   Tumor free slices cluster at the vertex and the skull base, so an
%   unmatched negative set lets the detector separate the classes based on differences in head
%   geometry. This sorts positives by normalized slice position and
%   draws negatives to the same histogram, ideally per patient.
%   Also enforces a guard band: a slice is only eligible as a negative if
%   it is at least x number of slices from the nearest slice with a tumor in
%   the same volume, which excludes partial volume tumor edges labelled
%   as clean.
%
%   `report` gives the achieved match. Feed it to bt.ctrl.positionProbe:
%   if a logistic fit on relPos alone still separates the classes, the
%   matching failed and the stage 1 number is inflated.

arguments
    T table
    opts.NBins (1,1) double  = 10
    opts.Ratio (1,1) double  = 1.0    % negatives per positive
    opts.Guard (1,1) double  = 3
    opts.Seed  (1,1) double  = 0
end

rng(opts.Seed, "twister");

isPos = T.tumorFrac > 0;
posIdx = find(isPos);

% ---- guard band ---------------------------------------------------------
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

% ---- histogram match on relPos -----------------------------------------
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
    chosen = [chosen; pool];   %#ok<AGROW>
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