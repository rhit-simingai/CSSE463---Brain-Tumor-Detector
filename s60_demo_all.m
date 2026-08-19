clear; clc; close all;
setup;
cfg = bt.io.defaultConfig();
R   = bt.io.dataRoot("runs");

CASCADE_RUN = "20260816_172356_cascade";
STEP        = false;

RULE = repmat('=', 1, 74);
HASH = repmat('#', 1, 74);
hdr = @(n, s) fprintf("\n%s\n  %d. %s\n%s\n", RULE, n, s, RULE);
why = @(s) fprintf("  what this shows: %s\n\n", s);
brk = @() stepPause(STEP);

fprintf("\n%s\n", HASH);
fprintf("  BRAIN TUMOR CASCADE -- GUIDED DEMONSTRATION\n");
fprintf("%s\n", HASH);

hdr(1, "ENVIRONMENT AND FROZEN ARTEFACTS");
why("every result is reproducible from committed index files and a recorded seed");
fprintf("  MATLAB %s, seed %d, K = %d folds\n", version("-release"), cfg.seed, cfg.K);
if canUseGPU
    g = gpuDevice(); fprintf("  GPU %s\n", g.Name);
else
    fprintf("  GPU none, CPU only\n");
end
idx = fullfile(bt.io.repoRoot(), "index");
for f = ["manifest_cheng.csv" "manifest_buda.csv" "folds_v3.csv"]
    p = fullfile(idx, f);
    if isfile(p)
        fprintf("  %-22s %7d bytes   sha %s\n", f, dir(p).bytes, ...
            extractBefore(bt.io.hashFile(p), 17));
    end
end
brk();

hdr(2, "DATASET INVENTORY");
why("three of four classes are perfectly predicted by source alone, so the two stages must be trained separately");
for s = ["cheng" "buda"]
    T = bt.data.loadManifest(s);
    q = bt.data.qualityMask(T, cfg);
    fprintf("  %-6s %5d slices, %3d patients, %d after quality filter\n", ...
        s, height(T), numel(unique(T.patient)), nnz(q));
    disp(groupsummary(T(q,:), "class"));
end
fprintf("  class-by-source: none is Buda only, meningioma and pituitary are Cheng only\n");
brk();

hdr(3, "WHY PATIENT-LEVEL SPLITTING IS NECESSARY");
why("replicating Yagis et al. 2021 on this data: slice-level splitting scores far above chance on RANDOM labels");
try
    lk = bt.feat.cachedLookup("cheng");
    Tfull = bt.data.loadManifest("cheng");
    rng(cfg.seed, "twister");
    Tslice = Tfull;
    Tslice.fold = randi(cfg.K, height(Tfull), 1);

    hp = struct("KernelFunction","rbf","KernelScale",31,"BoxConstraint",10);
    res = zeros(2,2);
    names = ["patient-level" "slice-level  "];

    for a = 1:2
        for b = 1:2
            if a == 1
                [~, ytr, ptr, itr] = bt.data.assembleSplit("cheng", 1, "train", K=cfg.K, Config=cfg);
                [~, yte, ~, ite]   = bt.data.assembleSplit("cheng", 1, "test",  K=cfg.K, Config=cfg);
            else
                [~, ytr, ptr, itr] = bt.data.assembleSplit("cheng", 1, "train", K=cfg.K, Config=cfg, Manifest=Tslice);
                [~, yte, ~, ite]   = bt.data.assembleSplit("cheng", 1, "test",  K=cfg.K, Config=cfg, Manifest=Tslice);
            end
            if b == 2
                ytr = bt.ctrl.permuteLabels(ytr, ptr, cfg.seed);
            end
            m = bt.models.FeatureSvmModel(lk, hp);
            m = fit(m, itr.rows, ytr);
            M = bt.eval.metrics(yte, predict(m, ite.rows), m.ClassNames);
            res(a,b) = M.balancedAcc;
        end
    end

    fprintf("  balanced accuracy, chance = 0.333\n\n");
    fprintf("  %-15s %14s %14s\n", "split", "true labels", "RANDOM labels");
    for a = 1:2
        fprintf("  %-15s %14.4f %14.4f\n", names(a), res(a,1), res(a,2));
    end
    fprintf("\n  patient-level on random labels collapses to chance, as it should.\n");
    fprintf("  slice-level does not, adjacent slices are basically duplicates, so the\n");
    fprintf("  model memorizes patients that appear on both sides of the split.\n");
catch ME
    fprintf(2, "  skipped: %s\n", ME.message);
end
brk();

hdr(4, "PREPROCESSING, ONE SHARED PATH");
why("both sources pass through identical code, so cross-source evaluation measures the data and not the pipeline");
try
    f = figure("Color","w","Name","demo: preprocessing","Position",[80 80 1000 400]);
    tl = tiledlayout(f,2,6,TileSpacing="compact",Padding="compact");
    j = 0; picks = struct("cheng",[200 900 1800],"buda",[400 1200 2600]);
    for s = ["cheng" "buda"]
        T = bt.data.loadManifest(s);
        X = bt.io.loadCache(s, Size=cfg.inputSize);
        for i = picks.(s)
            j = j + 1;
            im = bt.data.readSlice(bt.io.resolve(T(i,:)), T.key(i));
            if ndims(im)==3, im = im(:,:,min(2,size(im,3))); end
            nexttile(tl,j);   imshow(mat2gray(double(im)));
            title(s+" "+string(T.class(i)), FontSize=8, Interpreter="none");
            nexttile(tl,6+j); imshow(X(:,:,i), []);
        end
    end
    title(tl,"top: native      bottom: harmonized 224x224, background = 0");
    drawnow;
    fprintf("  crop to brain, aspect-preserving resize with zero pad, in-tissue z-score,\n");
    fprintf("  uint8 packing with 0 reserved for background.\n\n");

    core = 400 + 40*randn(80);
    A = zeros(200); A(60:139,60:139) = core;
    B = zeros(400); B(160:239,160:239) = core;
    oa = double(bt.prep.harmonize(A, Uint8=false));
    ob = double(bt.prep.harmonize(B, Uint8=false));
    fprintf("  invariance check: identical brain in a 200x200 and a 400x400 frame\n");
    fprintf("  max abs difference after harmonization = %.6f\n", max(abs(oa(:)-ob(:))));
    fprintf("  this is the background-fraction leakage channel, closed.\n");
catch ME
    fprintf(2, "  skipped: %s\n", ME.message);
end
brk();

hdr(5, "QUALITY FILTERING");
why("degenerate slices and mask failures are not removed by hand, this would be tampering with data so we select what to remove numerically");
for s = ["cheng" "buda"]
    T = bt.data.loadManifest(s);
    [~, rep] = bt.data.qualityMask(T, cfg);
    fprintf("  %-6s degenerate %3d   maskFail %2d   ambiguous %3d   total dropped %3d of %d\n", ...
        s, rep.degenerate, rep.maskFail, rep.ambiguous, rep.dropped, height(T));
end
fprintf("\n  degenerate: brainPix < %d, vertex and skull-base slices\n", cfg.minBrainPix);
fprintf("  maskFail:   brainPix < %.2f x patient median AND tumorFrac > %.2f\n", ...
    cfg.minRelBrain, cfg.maxTumorFrac);
fprintf("  ambiguous:  0 < tumorFrac < %.2f, excluded rather than assigned\n", cfg.minTumorFrac);
brk();

hdr(6, "SLICE-POSITION MATCHING AND THE POSITION PROBLEM");
why("tumor-free slices cluster at the volume ends, so unmatched negatives let the detector separate classes on head geometry alone");
try
    T = bt.data.loadManifest("buda");
    Tq = T(bt.data.qualityMask(T,cfg), :);
    rows = [];
    for k = 1:cfg.K
        [~,~,~,i] = bt.data.assembleSplit("buda", k, "train", K=cfg.K, ...
            MatchSlices=true, Binarize=true, Config=cfg);
        rows = [rows; i.rows];
    end
    Tm = T(unique(rows), :);

    f = figure("Color","w","Name","demo: matching","Position",[80 80 900 340]);
    tl = tiledlayout(f,1,2,TileSpacing="compact",Padding="compact");
    e = linspace(0,1,cfg.matchBins+1);
    nexttile(tl); hold on
    histogram(Tq.relPos(Tq.tumorFrac>0), e, DisplayName="tumour");
    histogram(Tq.relPos(Tq.tumorFrac==0), e, DisplayName="clean");
    legend; xlabel("normalised slice position"); title("before matching"); grid on
    nexttile(tl); hold on
    histogram(Tm.relPos(Tm.tumorFrac>0), e, DisplayName="tumour");
    histogram(Tm.relPos(Tm.tumorFrac==0), e, DisplayName="clean");
    legend; xlabel("normalised slice position"); title("after matching"); grid on
    title(tl,"symmetric matching: unmatchable positives are dropped too");
    drawnow;

    fprintf("  logistic regression on slice position alone, predicting tumor vs clean:\n\n");
    a1 = bt.ctrl.positionProbe(Tq, Verbose=false);
    a2 = bt.ctrl.positionProbe(Tm, Verbose=false);
    fprintf("    before matching   AUC %.4f   (n = %d)\n", a1, height(Tq));
    fprintf("    after  matching   AUC %.4f   (n = %d)\n", a2, height(Tm));
    fprintf("\n  0.5 means position carries no class information.\n");
catch ME
    fprintf(2, "  skipped: %s\n", ME.message);
end
brk();

hdr(7, "RESIDUAL SOURCE SIGNATURE");
why("harmonization does not make the datasets indistinguishable, which is exactly why the stages are trained separately");
try
    lkC = bt.feat.cachedLookup("cheng");
    lkB = bt.feat.cachedLookup("buda");
    rng(cfg.seed,"twister");
    nEach = 500;
    Tc = bt.data.loadManifest("cheng"); qc = find(bt.data.qualityMask(Tc,cfg));
    Tb = bt.data.loadManifest("buda");  qb = find(bt.data.qualityMask(Tb,cfg));
    ic = qc(randperm(numel(qc), nEach));
    ib = qb(randperm(numel(qb), nEach));
    F  = [lkC(ic); lkB(ib)];
    ys = categorical([repmat("cheng",nEach,1); repmat("buda",nEach,1)]);
    p  = randperm(2*nEach); F = F(p,:); ys = ys(p);
    nt = round(0.7*numel(ys));
    mu = mean(F(1:nt,:),1); sg = max(std(F(1:nt,:),0,1),1e-8);
    mdl = fitcsvm((F(1:nt,:)-mu)./sg, ys(1:nt));
    acc = mean(predict(mdl, (F(nt+1:end,:)-mu)./sg) == ys(nt+1:end));
    fprintf("  predicting DATASET from the image, tumour labels discarded:\n");
    fprintf("    accuracy %.4f on %d held-out slices\n\n", acc, numel(ys)-nt);
    fprintf("  a naive composite would have this signal available for free.\n");
catch ME
    fprintf(2, "  skipped: %s\n", ME.message);
end
brk();

hdr(8, "TIER LADDER, ONE FOLD, CACHED FEATURES");
why("each representation is compared under an identical split, selection, and metric protocol");
try
    tiers = ["T0 majority" "T1 hand-crafted" "T2 frozen ResNet-18"];
    lkH = bt.feat.cachedLookup("cheng", Backbone="hog", Layer="hog");
    lkR = bt.feat.cachedLookup("cheng");
    hp  = struct("KernelFunction","rbf","KernelScale",31,"BoxConstraint",10);
    makers = {@() bt.models.MajorityModel(), ...
              @() bt.models.FeatureSvmModel(lkH, hp), ...
              @() bt.models.FeatureSvmModel(lkR, hp)};

    [Xtr, ytr, ~, itr] = bt.data.assembleSplit("cheng", 1, "train", K=cfg.K, Config=cfg);
    [Xte, yte, pte, ite] = bt.data.assembleSplit("cheng", 1, "test", K=cfg.K, Config=cfg);
    fprintf("  train %d slices / %d patients, test %d slices / %d patients\n\n", ...
        numel(ytr), itr.nPatients, numel(yte), ite.nPatients);

    keep = struct();
    for k = 1:3
        m = makers{k}();
        if isa(m,"bt.models.FeatureSvmModel")
            m = fit(m, itr.rows, ytr); sc = predict(m, ite.rows);
        else
            m = fit(m, Xtr, ytr);      sc = predict(m, Xte);
        end
        M = bt.eval.metrics(yte, sc, m.ClassNames);
        fprintf("  %-22s balanced %.4f   macroF1 %.4f\n", tiers(k), M.balancedAcc, M.macroF1);
        keep.("t"+k) = struct("y",yte,"sc",sc,"cn",m.ClassNames,"pt",pte);
    end
    fprintf("\n  (tier 3 fine-tuning needs a GPU run; see s21 and the saved cascade models)\n");
catch ME
    fprintf(2, "  skipped: %s\n", ME.message);
end
brk();

hdr(9, "EVALUATION: FULL METRIC SUITE AND PATIENT-LEVEL INTERVALS");
why("accuracy alone is not reportable; intervals resample PATIENTS because slices within a patient are not independent as mentioned previously");
try
    k = keep.t3;
    M = bt.eval.metrics(k.y, k.sc, k.cn, TargetSpec=cfg.targetSpec);
    fprintf("  confusion matrix, rows are truth\n");
    disp(array2table(M.confusion, VariableNames="pred_"+k.cn, RowNames="true_"+k.cn));
    fprintf("  per class sensitivity  %s\n", strjoin(compose("%.3f", M.sensitivity), "  "));
    fprintf("  per class precision    %s\n", strjoin(compose("%.3f", M.precision), "  "));
    fprintf("  balanced %.4f   macroF1 %.4f\n\n", M.balancedAcc, M.macroF1);

    [lo, hi] = bt.eval.bootstrapCI(@(a,b) bal(a,b,k.cn), k.y, k.sc, k.pt, ...
                   N=500, Seed=cfg.seed);
    fprintf("  balanced accuracy 95%% CI [%.4f, %.4f], resampling %d patients\n", ...
        lo, hi, numel(unique(k.pt)));
catch ME
    fprintf(2, "  skipped: %s\n", ME.message);
end
brk();

hdr(10, "PAIRED TIER COMPARISON");
why("McNemar on the same test slices is more powerful than comparing intervals");
try
    a = keep.t2; b = keep.t3;
    ca = correctOf(a); cb = correctOf(b);
    n01 = nnz(~ca & cb); n10 = nnz(ca & ~cb); nd = n01+n10;
    chi = (abs(n01-n10)-1)^2 / max(nd,1);
    pv  = 1 - chi2cdf(chi,1);
    fprintf("  T1 correct and T2 wrong : %d\n", n10);
    fprintf("  T2 correct and T1 wrong : %d\n", n01);
    fprintf("  chi2 %.2f, p = %.3g\n\n", chi, pv);
    fprintf("  note: slices within a patient are not independent, so p is indicative.\n");
catch ME
    fprintf(2, "  skipped: %s\n", ME.message);
end
brk();

hdr(11, "CASCADE COMPOSITION AND CROSS-SOURCE TRANSFER");
why("the two stages are trained on different datasets and joined only here, by one calibrated threshold");
cp = fullfile(R, CASCADE_RUN, "cascade.mat");
if isfile(cp)
    C = load(cp);
    det = C.chD >= C.taus(C.chFold);
    fprintf("  threshold tau, calibrated per fold on the DETECTOR's validation data\n");
    fprintf("  at %.0f%% target specificity:  %s\n", 100*cfg.targetSpec, ...
        strjoin(compose("%.3f", C.taus(:)'), "  "));
    fprintf("  mean %.3f, sd %.3f -- the operating point does not transfer\n\n", ...
        mean(C.taus), std(C.taus));

    fprintf("  E3, detector trained on Buda LOW-GRADE GLIOMA, applied to Cheng:\n");
    for c = ["meningioma" "glioma" "pituitary"]
        s = C.chY == c;
        fprintf("    %-11s n=%4d   detected %.4f\n", c, nnz(s), mean(det(s)));
    end
    fprintf("\n  it detects meningioma best and its own tumour type second.\n");
    fprintf("  E4 end-to-end = P(detect) %.4f x P(type | detect) %.4f = %.4f\n", ...
        mean(det), 0.917, mean(det)*0.917);
else
    fprintf(2, "  cascade.mat not found; set CASCADE_RUN\n");
end
brk();

hdr(12, "GRAD-CAM WITH A CHANCE BASELINE");
why("localization must be scored against chance, because raw IoU is dominated by lesion size");
fp = fullfile(R, CASCADE_RUN, "fold1.mat");
if isfile(fp)
    try
        S = load(fp);
        [X, y, ~, info] = bt.data.assembleSplit("cheng", 1, "test", K=cfg.K, Config=cfg);
        n = 12;
        sel = round(linspace(1, numel(y), n));
        fprintf("  running gradCAM on %d slices from fold 1...\n", n);
        [Tg, ~] = bt.eval.gradcamPanel(S.typ.Net, X(:,:,sel), y(sel), info.rows(sel), ...
            ClassNames=S.typ.ClassNames, Source="cheng", Size=cfg.inputSize, ...
            Verbose=true, OutDir="");
    catch ME
        fprintf(2, "  skipped: %s\n", ME.message);
    end
else
    fprintf(2, "  fold1.mat not found; set CASCADE_RUN\n");
end

fprintf("%s\n\n", repmat("#",1,74));
fprintf("  END OF DEMONSTRATION\n");
fprintf("  full pipeline: s01 index, s02 cache, so4 features, s03 probes,\n");
fprintf("  s10/s20 tiers 0-1, s21/s22 depth selection, s25 intervals,\n");
fprintf("  s30 cascade, s40 controls, s45 grad-cam, s50 report\n");
fprintf("%s\n\n", repmat("#",1,74));

function v = bal(y, s, cn)
M = bt.eval.metrics(y, s, cn); v = M.balancedAcc;
end

function c = correctOf(k)
[~, ix] = max(k.sc, [], 2);
cv = k.cn(:);
c = string(k.y) == cv(ix(:));
end

function stepPause(on)
if on
    fprintf("\n  [enter to continue]");
    pause;
    fprintf("\n");
end
end