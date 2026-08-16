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
GRADCAM = "";

d = bt.io.runDir("report");
fig = fullfile(d, "figures");
fprintf("writing to %s\n", d);

full = [RUNS(:,1), fullfile(R, RUNS(:,2))];

fprintf("\n===== TABLE 1: tier ladder =====\n");
rows = cell(size(full,1), 1);
for k = 1:size(full,1)
    p = fullfile(full(k,2), "results.mat");
    if ~isfile(p), fprintf(2, "%s missing\n", full(k,1)); continue; end
    S = load(p); Rr = S.results;

    y = []; sc = []; pt = strings(0,1);
    for f = 1:size(Rr.models,1)
        m = Rr.models{f,1};
        y = [y; m.yTest]; sc = [sc; m.scores]; pt = [pt; m.patientTest];
    end
    cn = Rr.models{1,1}.model.ClassNames;
    M  = bt.eval.metrics(y, sc, cn, TargetSpec=cfg.targetSpec);

    [lo, hi] = bt.eval.bootstrapCI(@(a,b) balOf(a,b,cn), y, sc, pt, ...
                   N=cfg.bootN, Alpha=cfg.alpha, Seed=cfg.seed);
    if isfield(M, "auc")
        [alo, ahi] = bt.eval.bootstrapCI(@(a,b) aucOf(a,b,cn), y, sc, pt, ...
                         N=cfg.bootN, Alpha=cfg.alpha, Seed=cfg.seed);
        av = M.auc; sv = M.sensAtSpec;
    else
        alo = NaN; ahi = NaN; av = NaN; sv = NaN;
    end

    rows{k} = table(full(k,1), string(Rr.tag), numel(y), numel(unique(pt)), ...
        M.balancedAcc, lo, hi, M.macroF1, av, alo, ahi, sv, ...
        VariableNames = ["tier" "run" "nSlices" "nPatients" ...
                         "balanced" "balLo" "balHi" "macroF1" ...
                         "auc" "aucLo" "aucHi" "sensAtSpec"]);
end
T1 = vertcat(rows{~cellfun(@isempty, rows)});
disp(T1)
writetable(T1, fullfile(d, "table1_tiers.csv"));

fprintf("\n===== TABLE 2: McNemar =====\n");
T2t = bt.eval.tierCompare(full(startsWith(full(:,1), "T"), :), Seed=1);
writetable(T2t, fullfile(d, "table2_mcnemar_typer.csv"));
T2d = bt.eval.tierCompare(full(startsWith(full(:,1), "D"), :), Seed=1);
writetable(T2d, fullfile(d, "table2_mcnemar_detector.csv"));

fprintf("\n===== FIGURE 1: tier ladder =====\n");
f1 = figure("Color","w","Position",[80 80 900 380]);
tl = tiledlayout(f1,1,2,TileSpacing="compact",Padding="compact");

nexttile(tl);
s = startsWith(T1.tier, "T");
errorbar(1:nnz(s), T1.balanced(s), ...
    T1.balanced(s)-T1.balLo(s), T1.balHi(s)-T1.balanced(s), ...
    "o-", LineWidth=1.4, MarkerFaceColor="auto");
xticks(1:nnz(s)); xticklabels(T1.tier(s)); ylim([0.2 1]);
yline(1/3, "--", "chance"); grid on
ylabel("balanced accuracy"); title("Stage 2: tumour typing (Cheng)");

nexttile(tl);
s = startsWith(T1.tier, "D");
errorbar(1:nnz(s), T1.auc(s), ...
    T1.auc(s)-T1.aucLo(s), T1.aucHi(s)-T1.auc(s), ...
    "o-", LineWidth=1.4, MarkerFaceColor="auto");
xticks(1:nnz(s)); xticklabels(T1.tier(s)); ylim([0.4 1]);
yline(0.5, "--", "chance"); grid on
ylabel("ROC-AUC"); title("Stage 1: tumour detection (Buda)");
title(tl, "Tier ladder with patient-level 95% intervals");
exportgraphics(f1, fullfile(fig, "fig1_tiers.png"), Resolution=200);

fprintf("\n===== FIGURE 2: confusion matrices =====\n");
f2 = figure("Color","w","Position",[80 80 900 400]);
tl = tiledlayout(f2,1,2,TileSpacing="compact",Padding="compact");
for tag = ["T3" "D3"]
    k = find(full(:,1) == tag, 1);
    S = load(fullfile(full(k,2), "results.mat")); Rr = S.results;
    y = []; sc = [];
    for f = 1:size(Rr.models,1)
        m = Rr.models{f,1}; y = [y; m.yTest]; sc = [sc; m.scores];
    end
    cn = Rr.models{1,1}.model.ClassNames;
    [~, ix] = max(sc, [], 2); cv = cn(:);
    nexttile(tl);
    confusionchart(categorical(string(y), cn), ...
                   categorical(cv(ix(:)), cn), ...
                   RowSummary="row-normalized");
    title(tag);
end
title(tl, "Best tier per stage");
exportgraphics(f2, fullfile(fig, "fig2_confusion.png"), Resolution=200);

fprintf("\n===== FIGURE 3: detector ROC =====\n");
f3 = figure("Color","w","Position",[80 80 560 500]); hold on
for tag = ["D1" "D2" "D3"]
    k = find(full(:,1) == tag, 1);
    S = load(fullfile(full(k,2), "results.mat")); Rr = S.results;
    y = []; sc = [];
    for f = 1:size(Rr.models,1)
        m = Rr.models{f,1}; y = [y; m.yTest]; sc = [sc; m.scores];
    end
    cn = Rr.models{1,1}.model.ClassNames;
    M  = bt.eval.metrics(y, sc, cn, TargetSpec=cfg.targetSpec, PosClass="tumor");
    plot(M.roc.fpr, M.roc.tpr, LineWidth=1.6, ...
         DisplayName=sprintf("%s  AUC %.3f", tag, M.auc));
end
plot([0 1],[0 1],"k--",DisplayName="chance");
xline(1-cfg.targetSpec, ":", sprintf("spec %.2f", cfg.targetSpec));
xlabel("false positive rate"); ylabel("true positive rate");
title("Stage 1 detector, pooled folds"); legend(Location="southeast");
grid on; axis square; hold off
exportgraphics(f3, fullfile(fig, "fig3_roc.png"), Resolution=200);

cp = fullfile(R, CASCADE, "cascade.mat");
if isfile(cp)
    fprintf("\n===== FIGURE 4 and TABLE 3: cascade =====\n");
    C = load(cp);

    T3 = table(["meningioma";"glioma";"pituitary"], ...
        zeros(3,1), zeros(3,1), ...
        VariableNames=["type" "n" "detected"]);
    tps = C.taus(C.chFold);
    det = C.chD >= tps;
    for i = 1:3
        s = C.chY == T3.type(i);
        T3.n(i) = nnz(s);
        T3.detected(i) = mean(det(s));
    end
    disp(T3)
    writetable(T3, fullfile(d, "table3_e3_by_type.csv"));

    f4 = figure("Color","w","Position",[80 80 900 380]);
    tl = tiledlayout(f4,1,2,TileSpacing="compact",Padding="compact");

    nexttile(tl);
    bar(categorical(T3.type, T3.type), T3.detected);
    ylim([0 1]); ylabel("detection sensitivity"); grid on
    title("E3: Buda-trained detector on Cheng");

    nexttile(tl);
    if isfield(C, "swept")
        yyaxis left
        plot(C.swept(:,1), C.swept(:,3), "-o", LineWidth=1.5);
        ylabel("end-to-end accuracy");
        yyaxis right
        plot(C.swept(:,1), C.swept(:,2), "-s", LineWidth=1.2);
        ylabel("fraction detected");
        xline(mean(C.taus), "--", "calibrated tau");
        xlabel("detector threshold"); grid on
        title("E4 versus operating point");
    end
    title(tl, "Cascade behaviour");
    exportgraphics(f4, fullfile(fig, "fig4_cascade.png"), Resolution=200);
else
    fprintf(2, "\ncascade.mat not found at %s\n", cp);
end

if GRADCAM ~= ""
    gp = fullfile(R, GRADCAM, "cam_metrics.csv");
    if isfile(gp)
        fprintf("\n===== TABLE 4: Grad-CAM =====\n");
        G = readtable(gp, TextType="string");
        v = G(G.valid == 1, :);
        cls = unique(v.pred);
        T4 = table(cls, zeros(numel(cls),1), zeros(numel(cls),1), ...
                        zeros(numel(cls),1), zeros(numel(cls),1), ...
            VariableNames=["class" "n" "iouRatio" "pointing" "pointingRatio"]);
        for i = 1:numel(cls)
            s = v.pred == cls(i);
            T4.n(i) = nnz(s);
            T4.iouRatio(i) = mean(v.iou(s)) / mean(v.iouChance(s));
            T4.pointing(i) = mean(v.pointing(s));
            T4.pointingRatio(i) = mean(v.pointing(s)) / mean(v.pointingChance(s));
        end
        disp(T4)
        writetable(T4, fullfile(d, "table4_gradcam.csv"));
    end
end

fprintf("\nall outputs in %s\n", d);

function v = balOf(y, s, cn)
M = bt.eval.metrics(y, s, cn);
v = M.balancedAcc;
end

function v = aucOf(y, s, cn)
M = bt.eval.metrics(y, s, cn);
v = M.auc;
end