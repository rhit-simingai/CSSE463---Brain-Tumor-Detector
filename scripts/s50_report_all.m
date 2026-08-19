clear; clc;
setup;
cfg = bt.io.defaultConfig();
R   = bt.io.dataRoot("runs");

RUNS = [ ...
    "T0", "20260816_162515_t0_majority_v2"; ...
    "T1", "20260816_162525_t1_hog_svm_v2"; ...
    "T2", "20260816_112137_t2_resnet_svm_fixed"; ...
    "T3", "20260816_143615_t3_selected_res3_res4_res5"; ...
    "D0", "20260816_162530_d0_majority_v2"; ...
    "D1", "20260816_162544_d1_hog_svm_v2"; ...
    "D2", "20260816_112920_d2_resnet_svm_fixed2"; ...
    "D3", "20260816_152724_d3_selected_res2_res3_res4_res5"];

CASCADE = "20260816_172356_cascade";
GRADCAM = "20260816_184719_gradcam";

WHICH = "all";

d   = bt.io.runDir("report");
fig = fullfile(d, "figures");
full = [RUNS(:,1), fullfile(R, RUNS(:,2))];
fprintf("writing to %s\n\n", d);

want = @(k) WHICH == "all" || any(WHICH == k);

if want("fig1")
try
    fprintf("FIGURE 1  preprocessing\n");
    f = figure("Color","w","Position",[60 60 1100 420]);
    tl = tiledlayout(f, 2, 6, TileSpacing="compact", Padding="compact");
    picks = struct("cheng", [200 900 1800], "buda", [400 1200 2600]);

    raws = cell(1,6); harms = cell(1,6); labs = strings(1,6);
    j = 0;
    for s = ["cheng" "buda"]
        T = bt.data.loadManifest(s);
        X = bt.io.loadCache(s, Size=cfg.inputSize);
        idx = picks.(s);
        for i = idx
            j = j + 1;
            raws{j}  = bt.data.readSlice(bt.io.resolve(T(i,:)), T.key(i));
            harms{j} = X(:,:,i);
            labs(j)  = s + " " + string(T.class(i));
        end
    end
    for j = 1:6
        nexttile(tl, j);
        im = raws{j};
        if ndims(im) == 3, im = im(:,:,min(2,size(im,3))); end
        imshow(mat2gray(double(im)));
        title(labs(j), FontSize=8, Interpreter="none");
    end
    for j = 1:6
        nexttile(tl, 6+j);
        imshow(harms{j}, []);
    end
    ylabel(tl, "top: native      bottom: harmonised");
    title(tl, "Preprocessing: crop to brain, aspect-preserving resize, in-tissue z-score");
    exportgraphics(f, fullfile(fig, "fig1_preprocessing.png"), Resolution=200);
catch ME
    fprintf(2, "  fig1 failed: %s\n", ME.message);
end
end

if want("fig2") || want("tab7")
try
    fprintf("FIGURE 2 and TABLE 7  tier ladder\n");
    rows = cell(size(full,1),1);
    for k = 1:size(full,1)
        p = fullfile(full(k,2), "results.mat");
        if ~isfile(p), fprintf(2,"  %s missing\n", full(k,1)); continue; end
        [y, sc, pt, cn, tag] = poolFolds(p);
        M = bt.eval.metrics(y, sc, cn, TargetSpec=cfg.targetSpec);
        [lo, hi] = bt.eval.bootstrapCI(@(a,b) balOf(a,b,cn), y, sc, pt, ...
                       N=cfg.bootN, Alpha=cfg.alpha, Seed=cfg.seed);
        if isfield(M,"auc")
            [alo, ahi] = bt.eval.bootstrapCI(@(a,b) aucOf(a,b,cn), y, sc, pt, ...
                             N=cfg.bootN, Alpha=cfg.alpha, Seed=cfg.seed);
            av = M.auc; sv = M.sensAtSpec;
        else
            alo=NaN; ahi=NaN; av=NaN; sv=NaN;
        end
        rows{k} = table(full(k,1), tag, numel(y), numel(unique(pt)), ...
            M.balancedAcc, lo, hi, M.macroF1, av, alo, ahi, sv, ...
            VariableNames=["tier" "run" "nSlices" "nPatients" ...
                           "balanced" "balLo" "balHi" "macroF1" ...
                           "auc" "aucLo" "aucHi" "sensAtSpec"]);
    end
    T7 = vertcat(rows{~cellfun(@isempty,rows)});
    disp(T7);
    writetable(T7, fullfile(d, "table7_tiers.csv"));

    f = figure("Color","w","Position",[60 60 900 380]);
    tl = tiledlayout(f,1,2,TileSpacing="compact",Padding="compact");

    nexttile(tl);
    s = startsWith(T7.tier,"T");
    errorbar(1:nnz(s), T7.balanced(s), T7.balanced(s)-T7.balLo(s), ...
        T7.balHi(s)-T7.balanced(s), "o-", LineWidth=1.5, MarkerFaceColor="auto");
    xticks(1:nnz(s)); xticklabels(T7.tier(s)); xlim([0.5 nnz(s)+0.5]);
    ylim([0.2 1]); yline(1/3,"--","chance"); grid on
    ylabel("balanced accuracy"); title("Stage 2: typing (Cheng)");

    nexttile(tl);
    s = startsWith(T7.tier,"D");
    errorbar(1:nnz(s), T7.auc(s), T7.auc(s)-T7.aucLo(s), ...
        T7.aucHi(s)-T7.auc(s), "o-", LineWidth=1.5, MarkerFaceColor="auto");
    xticks(1:nnz(s)); xticklabels(T7.tier(s)); xlim([0.5 nnz(s)+0.5]);
    ylim([0.4 1]); yline(0.5,"--","chance"); grid on
    ylabel("ROC-AUC"); title("Stage 1: detection (Buda)");
    title(tl, "Tier ladder, patient-level 95% bootstrap intervals");
    exportgraphics(f, fullfile(fig,"fig2_tiers.png"), Resolution=200);
catch ME
    fprintf(2, "  fig2 failed: %s\n", ME.message);
end
end

if want("fig3")
try
    fprintf("FIGURE 3  detector ROC\n");
    f = figure("Color","w","Position",[60 60 560 520]); hold on
    for tag = ["D1" "D2" "D3"]
        k = find(full(:,1)==tag,1);
        [y, sc, ~, cn] = poolFolds(fullfile(full(k,2),"results.mat"));
        M = bt.eval.metrics(y, sc, cn, TargetSpec=cfg.targetSpec, PosClass="tumor");
        plot(M.roc.fpr, M.roc.tpr, LineWidth=1.7, ...
             DisplayName=sprintf("%s   AUC %.3f", tag, M.auc));
    end
    plot([0 1],[0 1],"k--",DisplayName="chance");
    xl = xline(1-cfg.targetSpec, ":", sprintf("spec %.2f", cfg.targetSpec));
    xl.Annotation.LegendInformation.IconDisplayStyle = "off";
    xlabel("false positive rate"); ylabel("true positive rate");
    title("Stage 1 detector, folds pooled"); legend(Location="southeast");
    grid on; axis square; hold off
    exportgraphics(f, fullfile(fig,"fig3_roc.png"), Resolution=200);
catch ME
    fprintf(2, "  fig3 failed: %s\n", ME.message);
end
end

if want("fig4")
try
    fprintf("FIGURE 4  confusion matrices\n");
    f = figure("Color","w","Position",[60 60 950 420]);
    tl = tiledlayout(f,1,2,TileSpacing="compact",Padding="compact");
    for tag = ["T3" "D3"]
        k = find(full(:,1)==tag,1);
        [y, sc, ~, cn] = poolFolds(fullfile(full(k,2),"results.mat"));
        [~, ix] = max(sc,[],2); cv = cn(:);
        nexttile(tl);
        confusionchart(categorical(string(y),cn), categorical(cv(ix(:)),cn), ...
            RowSummary="row-normalized");
        title(tag);
    end
    title(tl, "Best tier per stage");
    exportgraphics(f, fullfile(fig,"fig4_confusion.png"), Resolution=200);
catch ME
    fprintf(2, "  fig4 failed: %s\n", ME.message);
end
end

if want("fig5") || want("tab10")
try
    fprintf("FIGURE 5 and TABLE 10  cascade\n");
    C = load(fullfile(R, CASCADE, "cascade.mat"));
    det = C.chD >= C.taus(C.chFold);

    types = ["meningioma";"glioma";"pituitary"];
    T10 = table(types, zeros(3,1), zeros(3,1), ...
        VariableNames=["type" "n" "detected"]);
    for i = 1:3
        s = C.chY == T10.type(i);
        T10.n(i) = nnz(s);
        T10.detected(i) = mean(det(s));
    end
    disp(T10);
    writetable(T10, fullfile(d,"table10_e3_by_type.csv"));

    f = figure("Color","w","Position",[60 60 950 380]);
    tl = tiledlayout(f,1,2,TileSpacing="compact",Padding="compact");

    nexttile(tl);
    b = bar(categorical(T10.type, T10.type), T10.detected, 0.6);
    b.FaceColor = [0.25 0.45 0.75];
    ylim([0 1]); ylabel("detection sensitivity"); grid on
    text(1:3, T10.detected+0.03, compose("%.3f", T10.detected), ...
        HorizontalAlignment="center", FontSize=9);
    title("E3: Buda-trained detector applied to Cheng");

    nexttile(tl);
    if isfield(C,"swept")
        yyaxis left
        plot(C.swept(:,1), C.swept(:,3), "-o", LineWidth=1.6);
        ylabel("end-to-end accuracy"); ylim([0 1]);
        yyaxis right
        plot(C.swept(:,1), C.swept(:,2), "-s", LineWidth=1.3);
        ylabel("fraction detected"); ylim([0 1]);
        xline(mean(C.taus), "--", "calibrated tau");
        xlabel("detector threshold"); grid on
        title("E4 versus operating point");
    end
    title(tl, "Cascade behaviour");
    exportgraphics(f, fullfile(fig,"fig5_cascade.png"), Resolution=200);
catch ME
    fprintf(2, "  fig5 failed: %s\n", ME.message);
end
end

if want("fig6") && GRADCAM ~= ""
try
    fprintf("FIGURE 6 and TABLE 12  Grad-CAM\n");
    gd = fullfile(R, GRADCAM);
    G = readtable(fullfile(gd,"cam_metrics.csv"), TextType="string");
    v = G(G.valid==1, :);

    cls = unique(v.pred);
    T12 = table(cls, zeros(numel(cls),1), zeros(numel(cls),1), ...
                     zeros(numel(cls),1), zeros(numel(cls),1), ...
                     zeros(numel(cls),1), ...
        VariableNames=["class" "n" "iou" "iouRatio" "pointing" "pointingRatio"]);
    for i = 1:numel(cls)
        s = v.pred == cls(i);
        T12.n(i)             = nnz(s);
        T12.iou(i)           = mean(v.iou(s));
        T12.iouRatio(i)      = mean(v.iou(s)) / mean(v.iouChance(s));
        T12.pointing(i)      = mean(v.pointing(s));
        T12.pointingRatio(i) = mean(v.pointing(s)) / mean(v.pointingChance(s));
    end
    disp(T12);
    writetable(T12, fullfile(d,"table12_gradcam.csv"));

    f = figure("Color","w","Position",[60 60 950 380]);
    tl = tiledlayout(f,1,2,TileSpacing="compact",Padding="compact");

    nexttile(tl);
    bar(categorical(T12.class, T12.class), ...
        [T12.iouRatio T12.pointingRatio]);
    yline(1, "--", "chance", LineWidth=1.2);
    ylabel("ratio to chance"); grid on
    legend(["IoU" "pointing"], Location="northeast");
    title("Localisation relative to chance");

    nexttile(tl);
    bar(categorical(T12.class, T12.class), [T12.iou T12.pointing]);
    ylabel("raw value"); grid on
    legend(["IoU" "pointing"], Location="northeast");
    title("Raw values, dominated by lesion size");

    title(tl, sprintf("Grad-CAM on the typer, %d slices", height(v)));
    exportgraphics(f, fullfile(fig,"fig6_gradcam_summary.png"), Resolution=200);

    src = fullfile(gd, "gradcam_panel.png");
    if isfile(src)
        copyfile(src, fullfile(fig, "fig6b_gradcam_panel.png"));
        fprintf("  copied qualitative panel\n");
    end
catch ME
    fprintf(2, "  fig6 failed: %s\n", ME.message);
end
end

if want("fig7")
try
    fprintf("FIGURE 7  mask failure case\n");
    T = bt.data.loadManifest("buda");
    [gi,~] = findgroups(T.patient);
    medPix = splitapply(@median, T.brainPix, gi);
    bad = find(T.brainPix < cfg.minRelBrain*medPix(gi) & ...
               T.tumorFrac > cfg.maxTumorFrac & ...
               T.brainPix >= cfg.minBrainPix, 1);
    if isempty(bad)
        bad = find(T.brainPix < cfg.minBrainPix & T.tumorFrac > 0.3, 1);
    end
    if ~isempty(bad)
        p  = bt.io.resolve(T(bad,:));
        im = imread(p);
        mk = imread(replace(p, ".tif", "_mask.tif")) > 0;
        ch = double(im(:,:,cfg.budaChannel));

        f = figure("Color","w","Position",[60 60 900 320]);
        tl = tiledlayout(f,1,3,TileSpacing="compact",Padding="compact");
        nexttile(tl); imshow(mat2gray(ch)); title("FLAIR");
        nexttile(tl); imshow(mk); title("annotated abnormality");
        nexttile(tl); imshow(bt.prep.brainMask(ch)); title("brainMask output");
        title(tl, sprintf("Otsu splits within tissue on a bright lesion (%s slice %d)", ...
            T.patient(bad), T.sliceIdx(bad)), Interpreter="none");
        exportgraphics(f, fullfile(fig,"fig7_maskfail.png"), Resolution=200);
    end
catch ME
    fprintf(2, "  fig7 failed: %s\n", ME.message);
end
end

if want("tab8")
try
    fprintf("TABLE 8  McNemar\n");
    T8t = bt.eval.tierCompare(full(startsWith(full(:,1),"T"), :), Seed=1);
    writetable(T8t, fullfile(d,"table8_mcnemar_typer.csv"));
    T8d = bt.eval.tierCompare(full(startsWith(full(:,1),"D"), :), Seed=1);
    writetable(T8d, fullfile(d,"table8_mcnemar_detector.csv"));
catch ME
    fprintf(2, "  tab8 failed: %s\n", ME.message);
end
end

if want("tab1") || want("tab3")
try
    fprintf("TABLES 1 and 3  composition\n");
    parts = cell(2,1); folds = cell(2,1); j = 0;
    for s = ["cheng" "buda"]
        j = j + 1;
        T = bt.data.loadManifest(s);
        T = T(bt.data.qualityMask(T,cfg), :);
        parts{j} = groupsummary(T, ["source" "class"]);
        [gi, uf] = findgroups(T.fold);
        np = splitapply(@(p) numel(unique(p)), T.patient, gi);
        ns = splitapply(@numel, T.fold, gi);
        folds{j} = table(repmat(s,numel(uf),1), uf, np, ns, ...
            VariableNames=["source" "fold" "patients" "slices"]);
    end
    T1 = vertcat(parts{:}); disp(T1);
    writetable(T1, fullfile(d,"table1_class_by_source.csv"));
    T3 = vertcat(folds{:}); disp(T3);
    writetable(T3, fullfile(d,"table3_folds.csv"));
catch ME
    fprintf(2, "  tab1/tab3 failed: %s\n", ME.message);
end
end

if want("tab6")
try
    fprintf("TABLE 6  geometry probe\n");
    g = strings(0,1); a = [];
    for s = ["cheng" "buda"]
        T = bt.data.loadManifest(s);
        T = T(bt.data.qualityMask(T,cfg), :);
        G = [T.brainPix T.brainFrac];
        if s == "buda"
            y = categorical(T.tumorFrac > 0);
        else
            y = removecats(T.class);
        end
        rng(cfg.seed,"twister");
        cv = cvpartition(numel(y), "KFold", 5);
        acc = zeros(5,1);
        for f = 1:5
            m = fitcecoc(G(cv.training(f),:), y(cv.training(f)));
            acc(f) = mean(predict(m, G(cv.test(f),:)) == y(cv.test(f)));
        end
        g(end+1,1) = s; a(end+1,1) = mean(acc);
    end
    T6 = table(g, a, VariableNames=["source" "geometryOnlyAccuracy"]);
    disp(T6);
    writetable(T6, fullfile(d,"table6_geometry_probe.csv"));
catch ME
    fprintf(2, "  tab6 failed: %s\n", ME.message);
end
end

fprintf("\ndone. outputs in %s\n", d);

function [y, sc, pt, cn, tag] = poolFolds(p)
S = load(p); R = S.results;
y = []; sc = []; pt = strings(0,1);
for f = 1:size(R.models,1)
    m = R.models{f,1};
    y  = [y;  m.yTest];
    sc = [sc; m.scores];
    pt = [pt; m.patientTest];
end
cn  = R.models{1,1}.model.ClassNames;
tag = string(R.tag);
end

function v = balOf(y, s, cn)
M = bt.eval.metrics(y, s, cn); v = M.balancedAcc;
end

function v = aucOf(y, s, cn)
M = bt.eval.metrics(y, s, cn); v = M.auc;
end