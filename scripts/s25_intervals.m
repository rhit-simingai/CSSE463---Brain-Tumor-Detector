clear; clc;
setup;
cfg = bt.io.defaultConfig();

R = bt.io.dataRoot("runs");
runs = [ ...
    "T0  majority",        fullfile(R, "20260816_162515_t0_majority_v2"); ...
    "T1  hog+svm",         fullfile(R, "20260816_162525_t1_hog_svm_v2"); ...
    "T2  resnet frozen",   fullfile(R, "20260816_112137_t2_resnet_svm_fixed"); ...
    "T3  fine-tuned",      fullfile(R, "20260816_143615_t3_selected_res3_res4_res5"); ...
    "D0  majority",        fullfile(R, "20260816_162530_d0_majority_v2"); ...
    "D1  hog+svm",         fullfile(R, "20260816_162544_d1_hog_svm_v2"); ...
    "D2  resnet frozen",   fullfile(R, "20260816_112920_d2_resnet_svm_fixed2"); ...
    "D3  fine-tuned",      fullfile(R, "20260816_152724_d3_selected_res2_res3_res4_res5")];

rows = cell(size(runs,1), 1);

for k = 1:size(runs, 1)
    name = runs(k, 1);
    dir_ = runs(k, 2);
    p = fullfile(dir_, "results.mat");

    if ~isfile(p)
        fprintf(2, "%s: missing %s\n", name, p);
        continue
    end

    S = load(p);
    Rr = S.results;

    y = []; sc = []; pt = strings(0,1);
    for f = 1:size(Rr.models, 1)
        m = Rr.models{f, 1};
        y  = [y;  m.yTest];
        sc = [sc; m.scores];
        pt = [pt; m.patientTest];
    end
    cn = Rr.models{1,1}.model.ClassNames;

    M = bt.eval.metrics(y, sc, cn, TargetSpec=cfg.targetSpec);

    [loB, hiB] = bt.eval.bootstrapCI(@(yy,ss) balOf(yy,ss,cn), ...
                     y, sc, pt, N=cfg.bootN, Alpha=cfg.alpha, Seed=cfg.seed);

    if isfield(M, "auc")
        [loA, hiA] = bt.eval.bootstrapCI(@(yy,ss) aucOf(yy,ss,cn), ...
                         y, sc, pt, N=cfg.bootN, Alpha=cfg.alpha, Seed=cfg.seed);
        aucV = M.auc; sensV = M.sensAtSpec;
    else
        loA = NaN; hiA = NaN; aucV = NaN; sensV = NaN;
    end

    rows{k} = table(name, numel(y), numel(unique(pt)), ...
        M.balancedAcc, loB, hiB, aucV, loA, hiA, sensV, ...
        VariableNames = ["tier" "nSlices" "nPatients" ...
                         "balanced" "balLo" "balHi" ...
                         "auc" "aucLo" "aucHi" "sensAtSpec"]);

    fprintf("%-20s  bal %.4f [%.4f, %.4f]", name, M.balancedAcc, loB, hiB);
    if ~isnan(aucV)
        fprintf("   auc %.4f [%.4f, %.4f]   sens@spec %.4f", ...
            aucV, loA, hiA, sensV);
    end
    fprintf("\n");
end

T = vertcat(rows{~cellfun(@isempty, rows)});
fprintf("\n");
disp(T)

d = bt.io.runDir("intervals");
writetable(T, fullfile(d, "intervals.csv"));
fprintf("saved to %s\n", d);

function v = balOf(y, s, cn)
M = bt.eval.metrics(y, s, cn);
v = M.balancedAcc;
end

function v = aucOf(y, s, cn)
M = bt.eval.metrics(y, s, cn);
v = M.auc;
end