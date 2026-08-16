function [best, tbl] = gridSearch(makeModel, source, opts)
arguments
    makeModel function_handle
    source    (1,1) string
    opts.KernelScale   (1,:) double  = [8 16 31 62 124]
    opts.BoxConstraint (1,:) double  = [0.1 1 10 100]
    opts.K             (1,1) double  = 5
    opts.MatchSlices   (1,1) logical = false
    opts.Binarize      (1,1) logical = false
    opts.Seed          (1,1) double  = 0
    opts.Config        struct        = bt.io.defaultConfig()
    opts.Parallel      (1,1) logical = true
    opts.Verbose       (1,1) logical = true
end

cfg = opts.Config;
K   = opts.K;
mS  = opts.MatchSlices;
bZ  = opts.Binarize;
sd  = opts.Seed;

[KS, BC] = meshgrid(opts.KernelScale, opts.BoxConstraint);
KS = KS(:);
BC = BC(:);
nCombo = numel(KS);

valAcc = zeros(nCombo, 1);
valBal = zeros(nCombo, 1);
valSd  = zeros(nCombo, 1);

useParallel = opts.Parallel && ...
              license("test", "Distrib_Computing_Toolbox") && ...
              ~isempty(gcp("nocreate"));

if opts.Verbose
    fprintf("gridSearch: %d configs x %d folds", nCombo, K);
    if useParallel
        fprintf(" (parallel)");
    end
    fprintf("\n");
end

if useParallel
    parfor c = 1:nCombo
        [valAcc(c), valBal(c), valSd(c)] = ...
            evalConfig(makeModel, source, KS(c), BC(c), K, mS, bZ, sd, cfg);
    end
else
    for c = 1:nCombo
        [valAcc(c), valBal(c), valSd(c)] = ...
            evalConfig(makeModel, source, KS(c), BC(c), K, mS, bZ, sd, cfg);
        if opts.Verbose
            fprintf("  ks=%7.2f  C=%7.2f   valBal %.4f\n", ...
                KS(c), BC(c), valBal(c));
        end
    end
end

tbl = table(KS, BC, valAcc, valBal, valSd, ...
    VariableNames = ["kernelScale" "boxConstraint" ...
                     "valAccuracy" "valBalanced" "valBalancedStd"]);
tbl = sortrows(tbl, "valBalanced", "descend");

best = struct("KernelFunction", "rbf", ...
              "KernelScale",    tbl.kernelScale(1), ...
              "BoxConstraint",  tbl.boxConstraint(1));

if opts.Verbose
    if useParallel
        disp(tbl);
    end
    fprintf("\nbest: ks=%.2f C=%.2f  valBalanced %.4f\n", ...
        best.KernelScale, best.BoxConstraint, tbl.valBalanced(1));
    if height(tbl) > 1
        gap = tbl.valBalanced(1) - tbl.valBalanced(2);
        fprintf("runner-up gap: %.4f", gap);
        if gap < mean(tbl.valBalancedStd) / sqrt(K)
            fprintf("   (within fold noise; prefer the simpler setting)");
        end
        fprintf("\n");
    end
    if numel(opts.KernelScale) > 1 && ...
       (best.KernelScale == min(opts.KernelScale) || ...
        best.KernelScale == max(opts.KernelScale))
        fprintf(2, "WARNING: best KernelScale is at a grid edge; widen the range.\n");
    end
    if numel(opts.BoxConstraint) > 1 && ...
       (best.BoxConstraint == min(opts.BoxConstraint) || ...
        best.BoxConstraint == max(opts.BoxConstraint))
        fprintf(2, "WARNING: best BoxConstraint is at a grid edge.\n");
    end
end
end

function [a, b, s] = evalConfig(makeModel, source, ks, bc, K, mS, bZ, sd, cfg)
accs = zeros(K, 1);
bals = zeros(K, 1);

hp  = struct("KernelFunction", "rbf", ...
             "KernelScale", ks, "BoxConstraint", bc);
probe = makeModel(hp);
isFeat = isa(probe, "bt.models.FeatureSvmModel");

for f = 1:K
    [Xtr, ytr, ~, itr] = bt.data.assembleSplit(source, f, "train", ...
        K = K, MatchSlices = mS, Binarize = bZ, Seed = sd, Config = cfg);
    [Xva, yva, ~, iva] = bt.data.assembleSplit(source, f, "val", ...
        K = K, MatchSlices = mS, Binarize = bZ, Seed = sd, Config = cfg);

    mdl = makeModel(hp);
    if isFeat
        mdl = fit(mdl, itr.rows, ytr);
        sc  = predict(mdl, iva.rows);
    else
        mdl = fit(mdl, Xtr, ytr);
        sc  = predict(mdl, Xva);
    end

    M = bt.eval.metrics(yva, sc, mdl.ClassNames);
    accs(f) = M.accuracy;
    bals(f) = M.balancedAcc;
end

a = mean(accs);
b = mean(bals);
s = std(bals);
end