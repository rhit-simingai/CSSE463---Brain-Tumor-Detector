clear; clc;
setup;
cfg = bt.io.defaultConfig();

CASCADE_DIR = "C:/mldata/_runs/20260816_172356_cascade";
FOLD        = 1;
MAXSLICES   = 300;

p = fullfile(CASCADE_DIR, sprintf("fold%d.mat", FOLD));
if ~isfile(p)
    error("No fold file at %s. Set CASCADE_DIR to your cascade run.", p);
end
S = load(p);
typ = S.typ;
fprintf("loaded typer from %s\n", p);
fprintf("classes: %s\n", strjoin(typ.ClassNames, ", "));

[X, y, ~, info] = bt.data.assembleSplit("cheng", FOLD, "test", ...
    K=cfg.K, Config=cfg);
fprintf("fold %d test: %d slices, %d patients\n", ...
    FOLD, info.nSelected, info.nPatients);

d = bt.io.runDir("gradcam");

[T, fig] = bt.eval.gradcamPanel(typ.Net, X, y, info.rows, ...
    ClassNames   = typ.ClassNames, ...
    FeatureLayer = "res5b_relu", ...
    Source       = "cheng", ...
    Channel      = cfg.budaChannel, ...
    Size         = cfg.inputSize, ...
    Percentile   = 80, ...
    MaxSlices    = MAXSLICES, ...
    OutDir       = d);

writetable(T, fullfile(d, "cam_metrics.csv"));

v = T(T.valid, :);
if ~isempty(v)
    figure("Color", "w");
    histogram(v.pointing, [-0.25 0.25 0.75 1.25]);
    xticks([0 1]); xticklabels(["miss" "hit"]);
    ylabel("slices"); title("Grad-CAM pointing game");
    exportgraphics(gcf, fullfile(d, "pointing_hist.png"), Resolution=200);

    figure("Color", "w");
    boxchart(double(v.pred), v.iou);
    xticks(1:numel(typ.ClassNames));
    xticklabels(typ.ClassNames);
    ylabel("IoU with annotated tumour");
    title("Grad-CAM overlap by predicted class");
    exportgraphics(gcf, fullfile(d, "iou_by_class.png"), Resolution=200);

    [r, pv] = corr(v.iou, v.confidence, Type="Spearman");
    fprintf("\nSpearman(IoU, confidence) = %.3f  p=%.2g\n", r, pv);
end

save(fullfile(d, "gradcam.mat"), "T", "-v7.3");
fprintf("saved to %s\n", d);