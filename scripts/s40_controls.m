clear; clc;
setup;
cfg = bt.io.defaultConfig();

fprintf("=== CONTROL 1: permuted labels ===\n");
fprintf("Test performance must collapse to chance.\n\n");

lkC = bt.feat.cachedLookup("cheng");
lkB = bt.feat.cachedLookup("buda");

for spec = {"cheng", lkC, false, false, 0.333; ...
            "buda",  lkB, true,  true,  0.500}'
    src = spec{1}; lk = spec{2}; ms = spec{3}; bz = spec{4}; floorV = spec{5};

    bals = zeros(cfg.K, 1);
    for f = 1:cfg.K
        [~, ytr, ptr, itr] = bt.data.assembleSplit(src, f, "train", ...
            K=cfg.K, MatchSlices=ms, Binarize=bz, Config=cfg);
        [~, yte, ~, ite] = bt.data.assembleSplit(src, f, "test", ...
            K=cfg.K, MatchSlices=ms, Binarize=bz, Config=cfg);

        yp  = bt.ctrl.permuteLabels(ytr, ptr, f);
        mdl = bt.models.FeatureSvmModel(lk, ...
                struct("KernelFunction","rbf","KernelScale",31,"BoxConstraint",10));
        mdl = fit(mdl, itr.rows, yp);
        sc  = predict(mdl, ite.rows);
        M   = bt.eval.metrics(yte, sc, mdl.ClassNames);
        bals(f) = M.balancedAcc;
    end

    fprintf("%s permuted: balanced %.4f +/- %.4f  (chance %.3f)\n", ...
        src, mean(bals), std(bals), floorV);
    if mean(bals) > floorV + 0.10
        fprintf(2, "  FAIL: above chance. Leakage present.\n");
    else
        fprintf("  PASS\n");
    end
end

fprintf("\n=== CONTROL 2: brain masked out ===\n");
fprintf("Only background and padding remain. Must be at chance.\n\n");

net = imagePretrainedNetwork(cfg.backbone);
for spec = {"cheng", false, false, 0.333; "buda", true, true, 0.500}'
    src = spec{1}; ms = spec{2}; bz = spec{3}; floorV = spec{4};

    X  = bt.io.loadCache(src, Size=cfg.inputSize);
    Xm = bt.ctrl.maskOutBrain(X);
    Fm = bt.feat.backboneActivations(Xm, Layer="pool5", ...
             MiniBatch=cfg.miniBatch, Net=net);
    lkm = @(rows) Fm(rows, :);

    bals = zeros(cfg.K, 1);
    for f = 1:cfg.K
        [~, ytr, ~, itr] = bt.data.assembleSplit(src, f, "train", ...
            K=cfg.K, MatchSlices=ms, Binarize=bz, Config=cfg);
        [~, yte, ~, ite] = bt.data.assembleSplit(src, f, "test", ...
            K=cfg.K, MatchSlices=ms, Binarize=bz, Config=cfg);

        mdl = bt.models.FeatureSvmModel(lkm, ...
                struct("KernelFunction","rbf","KernelScale",31,"BoxConstraint",10));
        mdl = fit(mdl, itr.rows, ytr);
        sc  = predict(mdl, ite.rows);
        M   = bt.eval.metrics(yte, sc, mdl.ClassNames);
        bals(f) = M.balancedAcc;
    end

    fprintf("%s masked: balanced %.4f +/- %.4f  (chance %.3f)\n", ...
        src, mean(bals), std(bals), floorV);
    if mean(bals) > floorV + 0.10
        fprintf(2, "  FAIL: background alone separates the classes.\n");
    else
        fprintf("  PASS\n");
    end
end