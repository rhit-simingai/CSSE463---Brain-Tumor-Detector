clear; clc;
setup;
cfg = bt.io.defaultConfig();

fprintf("=== positionProbe: buda, all slices ===\n");
Tb = bt.data.loadManifest("buda");
qc = bt.data.qualityMask(Tb, cfg);
bt.ctrl.positionProbe(Tb(qc, :));

fprintf("\n=== positionProbe: buda, position-matched ===\n");
matched = [];
for f = 1:cfg.K
    [~, ~, ~, info] = bt.data.assembleSplit("buda", f, "train", ...
        K = cfg.K, MatchSlices = true, Binarize = true, Config = cfg);
    matched = [matched; info.rows];
end
matched = unique(matched);
bt.ctrl.positionProbe(Tb(matched, :));

fprintf("\n=== sourceProbe: cheng vs buda ===\n");
bt.ctrl.sourceProbe(Sources = ["cheng" "buda"], Config = cfg);