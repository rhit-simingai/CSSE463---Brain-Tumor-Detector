clear; clc;
setup;
cfg = bt.io.defaultConfig();

fprintf("=== T0 majority baseline ===\n");
r0 = bt.experiment.runCV(@() bt.models.MajorityModel(), "cheng", ...
    K = cfg.K, NumSeeds = 1, Tag = "t0_majority", Config = cfg);

fprintf("\n=== T1 handcrafted + SVM ===\n");
r1 = bt.experiment.runCV(@() bt.models.SvmModel(@bt.feat.handcrafted), ...
    "cheng", K = cfg.K, NumSeeds = 1 ...
    Tag = "t1_hog_svm", Config = cfg);