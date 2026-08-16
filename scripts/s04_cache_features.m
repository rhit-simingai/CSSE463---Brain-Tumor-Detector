clear; clc;
setup;
cfg = bt.io.defaultConfig();

net = imagePretrainedNetwork(cfg.backbone);
cacheRoot = bt.io.dataRoot("cache");

for s = ["cheng" "buda"]
    X = bt.io.loadCache(s, Size=cfg.inputSize);
    fprintf("extracting %s: %d slices\n", s, size(X,3));
    tic;
    F = bt.feat.backboneActivations(X, Backbone=cfg.backbone, ...
            Layer="pool5", MiniBatch=cfg.miniBatch, Net=net);
    fprintf("  %d x %d in %.0f s\n", size(F,1), size(F,2), toc);

    out = fullfile(cacheRoot, sprintf("feat_%s_%s_pool5.mat", s, cfg.backbone));
    save(out, "F", "-v7.3");
    fprintf("wrote %s (%.0f MB)\n", out, dir(out).bytes/1e6);
end