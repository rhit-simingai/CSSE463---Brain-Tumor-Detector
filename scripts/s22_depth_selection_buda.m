clear; clc;
setup;
cfg = bt.io.defaultConfig();
cfg.maxEpochs = 20;
cfg.miniBatch = 32;

depths = {"res5", ["res4" "res5"], ["res3" "res4" "res5"], ...
          ["res2" "res3" "res4" "res5"]};
names  = ["res5" "res4_res5" "res3_res4_res5" "res2_res3_res4_res5"];

valAuc = zeros(numel(depths), cfg.K);
valBal = zeros(numel(depths), cfg.K);

for d = 1:numel(depths)
    for f = 1:cfg.K
        rng(cfg.seed, "twister");
        [Xtr, ytr] = bt.data.assembleSplit("buda", f, "train", ...
            K=cfg.K, MatchSlices=true, Binarize=true, ...
            Seed=cfg.seed, Config=cfg);
        [Xva, yva] = bt.data.assembleSplit("buda", f, "val", ...
            K=cfg.K, MatchSlices=true, Binarize=true, ...
            Seed=cfg.seed, Config=cfg);

        c = cfg;
        c.unfreeze = depths{d};
        c.plots = "none";

        m = bt.models.CnnModel(c);
        m = setValidation(m, Xva, yva);
        m = fit(m, Xtr, ytr);
        sc = predict(m, Xva);
        M  = bt.eval.metrics(yva, sc, m.ClassNames, TargetSpec=cfg.targetSpec);

        valAuc(d, f) = M.auc;
        valBal(d, f) = M.balancedAcc;

        fprintf("[depth %s] fold %d: val auc %.4f  bal %.4f\n", ...
            names(d), f, M.auc, M.balancedAcc);
    end
    fprintf("[depth %s] mean val auc %.4f +/- %.4f\n\n", ...
        names(d), mean(valAuc(d,:)), std(valAuc(d,:)));
end

[~, best] = max(mean(valAuc, 2));
fprintf("SELECTED on validation AUC: %s (%.4f)\n\n", ...
    names(best), mean(valAuc(best,:)));

disp(table(names', mean(valAuc,2), std(valAuc,0,2), ...
                  mean(valBal,2), std(valBal,0,2), ...
    VariableNames=["depth" "valAuc" "valAucStd" "valBalanced" "valBalStd"]))

if best == numel(depths)
    fprintf(2, "WARNING: deepest option won; the grid is at its edge.\n");
end

cfgBest = cfg;
cfgBest.unfreeze = depths{best};
bt.experiment.runCV(@() bt.models.CnnModel(cfgBest), "buda", ...
    K=5, NumSeeds=3, MatchSlices=true, Binarize=true, ...
    Tag="d3_selected_" + names(best), Config=cfgBest);