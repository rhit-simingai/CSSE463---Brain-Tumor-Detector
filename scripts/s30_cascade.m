clear; clc;
setup;
cfg = bt.io.defaultConfig();
cfg.maxEpochs = 20;
cfg.miniBatch = 32;

cfgDet = cfg; cfgDet.unfreeze = ["res2" "res3" "res4" "res5"];
cfgTyp = cfg; cfgTyp.unfreeze = ["res3" "res4" "res5"];

K = cfg.K;
d = bt.io.runDir("cascade");
fprintf("run directory: %s\n", d);

e1    = nan(K, 3);
e2    = nan(K, 2);
taus  = nan(K, 1);
calib = cell(K, 1);
tcRef = strings(1, 0);

chY = []; chD = []; chS = []; chFold = []; chPat = strings(0,1);

for f = 1:K
    fprintf("\n===== fold %d of %d =====\n", f, K);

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

    if isempty(tcRef)
        tcRef = typ.ClassNames;
    elseif ~isequal(tcRef, typ.ClassNames)
        error("bt:cascade:classDrift", ...
            "fold %d typer classes [%s] differ from fold 1 [%s].", ...
            f, strjoin(typ.ClassNames, ","), strjoin(tcRef, ","));
    end

    casc = bt.models.Cascade(det, typ, cfg.targetSpec);
    ok = true;
    try
        casc = calibrate(casc, Xva, yva);
    catch ME
        fprintf(2, "fold %d calibration failed: %s\n", f, ME.message);
        ok = false;
    end

    if ok
        taus(f)  = casc.Tau;
        calib{f} = casc.Calibration;
        fprintf("tau %.4f  (val spec %.4f, sens %.4f, scores %.3f-%.3f)\n", ...
            casc.Tau, casc.Calibration.achievedSpecificity, ...
            casc.Calibration.achievedSensitivity, ...
            casc.Calibration.scoreMin, casc.Calibration.scoreMax);
        [~, dsc, tsc] = predict(casc, Cte);
    else
        dsc = detectorScore(casc, predict(det, Cte));
        tsc = predict(typ, Cte);
    end

    chY    = [chY;    cte];
    chD    = [chD;    dsc];
    chS    = [chS;    tsc];
    chFold = [chFold; repmat(f, numel(cte), 1)];
    chPat  = [chPat;  cpt];

    save(fullfile(d, sprintf("fold%d.mat", f)), ...
         "det", "typ", "casc", "Md", "Mt", "-v7.3");
    fprintf("fold %d saved\n", f);
end

typerClasses = tcRef;
tc = typerClasses(:);
[~, ti] = max(chS, [], 2);

valid = ~isnan(taus);
if ~all(valid)
    fprintf(2, "\n%d of %d folds failed calibration; using median tau for those.\n", ...
        nnz(~valid), K);
    taus(~valid) = median(taus(valid));
end
tauPerSlice = taus(chFold);
detected    = chD >= tauPerSlice;

fprintf("\n========== SUMMARY ==========\n");
fprintf("E1 buda detector  auc %.4f +/- %.4f   sens@spec %.4f +/- %.4f\n", ...
    mean(e1(:,1),"omitnan"), std(e1(:,1),"omitnan"), ...
    mean(e1(:,2),"omitnan"), std(e1(:,2),"omitnan"));
fprintf("E2 cheng typer    balanced %.4f +/- %.4f   macroF1 %.4f +/- %.4f\n", ...
    mean(e2(:,1),"omitnan"), std(e2(:,1),"omitnan"), ...
    mean(e2(:,2),"omitnan"), std(e2(:,2),"omitnan"));
fprintf("tau %.4f +/- %.4f   (range %.4f - %.4f)\n\n", ...
    mean(taus), std(taus), min(taus), max(taus));

fprintf("E3 cross-source detection sensitivity on Cheng, BY TUMOUR TYPE\n");
fprintf("   detector trained on Buda low-grade glioma, FLAIR channel\n");
fprintf("   each fold gated by its own tau; sensitivity only\n\n");
for c = ["meningioma" "glioma" "pituitary"]
    s = chY == c;
    if ~any(s), continue; end
    fprintf("  %-11s n=%4d   detected %.4f\n", c, nnz(s), mean(detected(s)));
end
fprintf("  %-11s n=%4d   detected %.4f\n\n", "OVERALL", numel(chY), mean(detected));

pred = tc(ti(:));
pred(~detected) = "none";
pred = categorical(pred, bt.data.classNames());

fprintf("E4 end-to-end cascade\n");
C = confusionmat(categorical(string(chY), bt.data.classNames()), pred, ...
        Order = categorical(bt.data.classNames(), bt.data.classNames()));
disp(array2table(C, VariableNames="pred_"+bt.data.classNames(), ...
                    RowNames="true_"+bt.data.classNames()));
fprintf("full-pipeline accuracy %.4f\n", mean(string(chY) == string(pred)));
fprintf("  = P(detect) %.4f  x  P(type | detect) %.4f\n\n", ...
    mean(detected), mean(string(chY(detected)) == string(pred(detected))));

fprintf("E4 versus threshold\n");
sweep = unique([0 0.1:0.1:0.9 0.95 0.99 mean(taus)]);
swept = nan(numel(sweep), 3);
for k = 1:numel(sweep)
    t = sweep(k);
    p = tc(ti(:));
    p(chD < t) = "none";
    swept(k,:) = [t mean(chD >= t) mean(string(chY) == p)];
    fprintf("  tau %.3f   detected %.4f   E4 %.4f\n", swept(k,1), swept(k,2), swept(k,3));
end

save(fullfile(d, "cascade.mat"), "e1", "e2", "taus", "calib", "swept", ...
     "chY", "chD", "chS", "chFold", "chPat", "typerClasses", "-v7.3");
fprintf("\nsaved to %s\n", d);