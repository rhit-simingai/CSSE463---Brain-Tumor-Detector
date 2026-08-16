clear; clc;
setup;
cfg = bt.io.defaultConfig();
cfg.maxEpochs = 20;
cfg.miniBatch = 32;

cfgDet = cfg; cfgDet.unfreeze = ["res2" "res3" "res4" "res5"];
cfgTyp = cfg; cfgTyp.unfreeze = ["res3" "res4" "res5"];

K = cfg.K;
d = bt.io.runDir("cascade");

e1   = zeros(K, 3);
e2   = zeros(K, 2);
taus = zeros(K, 1);
calib = cell(K, 1);

chY = []; chD = []; chS = []; chFold = []; chPat = strings(0,1);

for f = 1:K
    fprintf("\n===== fold %d =====\n", f);

    rng(cfg.seed, "twister");
    [Xtr, ytr] = bt.data.assembleSplit("buda", f, "train", K=K, ...
        MatchSlices=true, Binarize=true, Seed=cfg.seed, Config=cfg);
    [Xva, yva] = bt.data.assembleSplit("buda", f, "val", K=K, ...
        MatchSlices=true, Binarize=true, Seed=cfg.seed, Config=cfg);
    [Xte, yte] = bt.data.assembleSplit("buda", f, "test", K=K, ...
        MatchSlices=true, Binarize=true, Seed=cfg.seed, Config=cfg);

    det = bt.models.CnnModel(cfgDet);
    det = setValidation(det, Xva, yva);
    det = fit(det, Xtr, ytr);

    Md = bt.eval.metrics(yte, predict(det, Xte), det.ClassNames, ...
             TargetSpec=cfg.targetSpec, PosClass="tumor");
    e1(f,:) = [Md.auc Md.sensAtSpec Md.balancedAcc];
    fprintf("E1 buda: auc %.4f  sens@spec %.4f\n", Md.auc, Md.sensAtSpec);

    rng(cfg.seed, "twister");
    [Ctr, ctr] = bt.data.assembleSplit("cheng", f, "train", K=K, Config=cfg);
    [Cva, cva] = bt.data.assembleSplit("cheng", f, "val",   K=K, Config=cfg);
    [Cte, cte, cpt] = bt.data.assembleSplit("cheng", f, "test", K=K, Config=cfg);

    typ = bt.models.CnnModel(cfgTyp);
    typ = setValidation(typ, Cva, cva);
    typ = fit(typ, Ctr, ctr);

    Mt = bt.eval.metrics(cte, predict(typ, Cte), typ.ClassNames);
    e2(f,:) = [Mt.balancedAcc Mt.macroF1];
    fprintf("E2 cheng: balanced %.4f  macroF1 %.4f\n", Mt.balancedAcc, Mt.macroF1);

    casc = bt.models.Cascade(det, typ, cfg.targetSpec);
    casc = calibrate(casc, Xva, yva);
    taus(f)  = casc.Tau;
    calib{f} = casc.Calibration;
    fprintf("tau %.4f  (val spec %.4f, sens %.4f, score range %.3f-%.3f)\n", ...
        casc.Tau, casc.Calibration.achievedSpecificity, ...
        casc.Calibration.achievedSensitivity, ...
        casc.Calibration.scoreMin, casc.Calibration.scoreMax);

    [~, dsc, tsc] = predict(casc, Cte);
    chY    = [chY;    cte];
    chD    = [chD;    dsc];
    chS    = [chS;    tsc];
    chFold = [chFold; repmat(f, numel(cte), 1)];
    chPat  = [chPat;  cpt];

    save(fullfile(d, sprintf("fold%d.mat", f)), ...
         "det", "typ", "casc", "Md", "Mt", "-v7.3");
end

typerClasses = casc.TyperClasses;
tauPerSlice  = taus(chFold);
detected     = chD >= tauPerSlice;

fprintf("\n========== SUMMARY ==========\n");
fprintf("E1 buda detector  auc %.4f +/- %.4f   sens@spec %.4f +/- %.4f\n", ...
    mean(e1(:,1)), std(e1(:,1)), mean(e1(:,2)), std(e1(:,2)));
fprintf("E2 cheng typer    balanced %.4f +/- %.4f   macroF1 %.4f +/- %.4f\n", ...
    mean(e2(:,1)), std(e2(:,1)), mean(e2(:,2)), std(e2(:,2)));
fprintf("tau %.4f +/- %.4f   (range %.4f - %.4f)\n\n", ...
    mean(taus), std(taus), min(taus), max(taus));

fprintf("E3 cross-source detection sensitivity on Cheng, BY TUMOUR TYPE\n");
fprintf("   detector trained on Buda low-grade glioma, FLAIR\n");
fprintf("   each fold gated by ITS OWN tau; sensitivity only\n\n");
for c = ["meningioma" "glioma" "pituitary"]
    s = chY == c;
    if ~any(s), continue; end
    fprintf("  %-11s n=%4d   detected %.4f\n", c, nnz(s), mean(detected(s)));
end
fprintf("  %-11s n=%4d   detected %.4f\n\n", "OVERALL", numel(chY), mean(detected));

pred = strings(numel(chY), 1);
[~, ti] = max(chS, [], 2);
tc = typerClasses(:);
pred = tc(ti(:));
pred(~detected) = "none";
pred = categorical(pred, bt.data.classNames());

fprintf("E4 end-to-end cascade\n");
C = confusionmat(chY, pred, ...
        Order=categorical(bt.data.classNames(), bt.data.classNames()));
disp(array2table(C, VariableNames="pred_"+bt.data.classNames(), ...
                    RowNames="true_"+bt.data.classNames()));
fprintf("full-pipeline accuracy %.4f\n", mean(chY == pred));
fprintf("  = P(detect) %.4f  x  P(type | detect) %.4f\n\n", ...
    mean(detected), mean(chY(detected) == pred(detected)));

fprintf("E4 versus threshold\n");
for t = [0 0.1:0.1:0.9 mean(taus)]
    p = tc(ti(:));
    p(chD < t) = "none";
    p = categorical(p, bt.data.classNames());
    fprintf("  tau %.3f   detected %.4f   E4 %.4f\n", ...
        t, mean(chD >= t), mean(chY == p));
end

save(fullfile(d, "cascade.mat"), "e1", "e2", "taus", "calib", ...
     "chY", "chD", "chS", "chFold", "chPat", "typerClasses", "-v7.3");
fprintf("\nsaved to %s\n", d);