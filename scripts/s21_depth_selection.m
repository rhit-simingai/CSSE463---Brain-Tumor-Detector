clear; clc;
setup;
cfg = bt.io.defaultConfig();
cfg.maxEpochs = 20;
cfg.miniBatch = 32;

depths = {"res5", ["res4" "res5"], ["res3" "res4" "res5"]};
names  = ["res5" "res4_res5" "res3_res4_res5"];

valBal = zeros(numel(depths), cfg.K);

for d = 1:numel(depths)
    for f = 1:cfg.K
        rng(cfg.seed, "twister");
        [Xtr, ytr] = bt.data.assembleSplit("cheng", f, "train", ...
            K=cfg.K, Config=cfg);
        [Xva, yva] = bt.data.assembleSplit("cheng", f, "val", ...
            K=cfg.K, Config=cfg);

        c = cfg;
        c.unfreeze = depths{d};
        c.plots = "none";

        m = bt.models.CnnModel(c);
        m = setValidation(m, Xva, yva);
        m = fit(m, Xtr, ytr);
        sc = predict(m, Xva);
        M  = bt.eval.metrics(yva, sc, m.ClassNames);
        valBal(d, f) = M.balancedAcc;

        fprintf("[depth %s] fold %d: val balanced %.4f\n", ...
            names(d), f, M.balancedAcc);
    end
    fprintf("[depth %s] mean val balanced %.4f +/- %.4f\n\n", ...
        names(d), mean(valBal(d,:)), std(valBal(d,:)));
end

[~, best] = max(mean(valBal, 2));
fprintf("SELECTED on validation: %s (%.4f)\n\n", ...
    names(best), mean(valBal(best,:)));

disp(table(names', mean(valBal,2), std(valBal,0,2), ...
    VariableNames=["depth" "valBalanced" "valStd"]))

cfgBest = cfg;
cfgBest.unfreeze = depths{best};
bt.experiment.runCV(@() bt.models.CnnModel(cfgBest), "cheng", ...
    K=5, NumSeeds=3, Tag="t3_selected_" + names(best), Config=cfgBest);