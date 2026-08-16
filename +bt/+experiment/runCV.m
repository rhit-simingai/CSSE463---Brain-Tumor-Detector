function results = runCV(modelFcn, source, opts)
arguments
    modelFcn function_handle
    source   (1,1) string
    opts.K           (1,1) double  = 5
    opts.NumSeeds    (1,1) double  = 3
    opts.MatchSlices (1,1) logical = false
    opts.Binarize    (1,1) logical = false
    opts.Tag         (1,1) string  = "untagged"
    opts.Config      struct        = bt.io.defaultConfig()
    opts.Save        (1,1) logical = true
    opts.Verbose     (1,1) logical = true
end

cfg = opts.Config;
K   = opts.K;
S   = opts.NumSeeds;

rows   = cell(K * S, 1);
models = cell(K, S);
r      = 0;

for f = 1:K
    for si = 1:S
        seed = cfg.seed + si - 1;
        rng(seed, "twister");

        [Xtr, ytr, ptr, itr] = bt.data.assembleSplit(source, f, "train", ...
            K = K, MatchSlices = opts.MatchSlices, ...
            Binarize = opts.Binarize, Seed = seed, Config = cfg);

        [Xva, yva, ~, iva] = bt.data.assembleSplit(source, f, "val", ...
            K = K, MatchSlices = opts.MatchSlices, ...
            Binarize = opts.Binarize, Seed = seed, Config = cfg);

        [Xte, yte, pte, ite] = bt.data.assembleSplit(source, f, "test", ...
            K = K, MatchSlices = opts.MatchSlices, ...
            Binarize = opts.Binarize, Seed = seed, Config = cfg);

        mdl = modelFcn();
        if isa(mdl, "bt.models.FeatureSvmModel")
            mdl = setValidation(mdl, iva.rows, yva);
            mdl = fit(mdl, itr.rows, ytr);
            sc  = predict(mdl, ite.rows);
        else
            mdl = setValidation(mdl, Xva, yva);
            mdl = fit(mdl, Xtr, ytr);
            sc  = predict(mdl, Xte);
        end

        cn = mdl.ClassNames;
        M  = bt.eval.metrics(yte, sc, cn, TargetSpec = cfg.targetSpec);

        r = r + 1;
        rows{r} = table(f, seed, numel(ytr), numel(yva), numel(yte), ...
            numel(unique(ptr)), numel(unique(pte)), ...
            M.accuracy, M.balancedAcc, M.macroF1, ...
            getfielddef(M, "auc", NaN), getfielddef(M, "prauc", NaN), ...
            getfielddef(M, "sensAtSpec", NaN), ...
            VariableNames = ["fold" "seed" "nTrain" "nVal" "nTest" ...
                             "patTrain" "patTest" "accuracy" ...
                             "balancedAcc" "macroF1" "auc" "prauc" ...
                             "sensAtSpec"]);

        models{f, si} = struct("model", mdl, "metrics", M, ...
                               "trainInfo", itr, "valInfo", iva, ...
                               "testInfo", ite, "yTest", yte, ...
                               "scores", sc, "patientTest", pte, ...
                               "seed", seed);

        if opts.Verbose
            fprintf("[%s] fold %d seed %d: acc %.4f  bal %.4f  macroF1 %.4f", ...
                opts.Tag, f, seed, M.accuracy, M.balancedAcc, M.macroF1);
            if isfield(M, "auc")
                fprintf("  auc %.4f", M.auc);
            end
            fprintf("\n");
        end
    end
end

perRun = vertcat(rows{:});

mvars = ["accuracy" "balancedAcc" "macroF1" "auc" "prauc" "sensAtSpec"];
num = varfun(@(v) mean(v, "omitnan"), perRun, InputVariables = mvars);
sd  = varfun(@(v) std(v,  "omitnan"), perRun, InputVariables = mvars);
num.Properties.VariableNames = "mean_" + mvars;
sd.Properties.VariableNames  = "std_"  + mvars;

foldMean = groupsummary(perRun, "fold", "mean", mvars);
byFold   = varfun(@(v) std(v, "omitnan"), foldMean, ...
                  InputVariables = "mean_" + mvars);
byFold.Properties.VariableNames = "foldStd_" + mvars;

results = struct();
results.tag      = opts.Tag;
results.source   = source;
results.config   = cfg;
results.numSeeds = S;
results.perRun   = perRun;
results.mean     = num;
results.std      = sd;
results.foldStd  = byFold;
results.models   = models;

if opts.Verbose
    fprintf("\n[%s] %d folds x %d seeds\n", opts.Tag, K, S);
    fprintf("  accuracy    %.4f +/- %.4f  (fold %.4f)\n", ...
        num.mean_accuracy, sd.std_accuracy, byFold.foldStd_accuracy);
    fprintf("  balancedAcc %.4f +/- %.4f  (fold %.4f)\n", ...
        num.mean_balancedAcc, sd.std_balancedAcc, byFold.foldStd_balancedAcc);
    fprintf("  macroF1     %.4f +/- %.4f  (fold %.4f)\n", ...
        num.mean_macroF1, sd.std_macroF1, byFold.foldStd_macroF1);
    if ~isnan(num.mean_auc)
        fprintf("  auc         %.4f +/- %.4f  (fold %.4f)\n", ...
            num.mean_auc, sd.std_auc, byFold.foldStd_auc);
        fprintf("  prauc       %.4f +/- %.4f\n", num.mean_prauc, sd.std_prauc);
        fprintf("  sens@spec%.2f %.4f +/- %.4f\n", ...
            cfg.targetSpec, num.mean_sensAtSpec, sd.std_sensAtSpec);
    end
end

if opts.Save
    d = bt.io.runDir(opts.Tag);
    save(fullfile(d, "results.mat"), "results", "-v7.3");
    writetable(perRun, fullfile(d, "per_run.csv"));
    c = cfg;
    save(fullfile(d, "config.mat"), "c");
    results.dir = d;
    if opts.Verbose
        fprintf("  saved to %s\n", d);
    end
end
end

function v = getfielddef(s, f, dflt)
if isfield(s, f)
    v = s.(f);
else
    v = dflt;
end
end