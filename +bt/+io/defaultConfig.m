function cfg = defaultConfig()
cfg = struct();

cfg.seed        = 0;
cfg.numSeeds    = 3;
cfg.K           = 5;
cfg.nested      = false;

cfg.inputSize   = 224;
cfg.backbone    = "resnet18";
cfg.clipSigma   = 3;
cfg.loPct       = 1;
cfg.hiPct       = 99;
cfg.cropMargin  = 4;

cfg.matchBins   = 10;
cfg.matchRatio  = 1.0;
cfg.guardSlices = 2;

cfg.minBrain     = 0.05;
cfg.minBrainPix  = 3000;
cfg.minRelBrain  = 0.35;
cfg.maxTumorFrac = 0.30;
cfg.minTumorFrac = 0.01;

cfg.budaChannel = 2;
cfg.maxCases    = 300;

cfg.miniBatch   = 64;
cfg.maxEpochs   = 30;
cfg.patience    = 10;
cfg.lrHead      = 1e-3;
cfg.lrFineTune  = 1e-4;
cfg.execEnv     = "auto";

cfg.targetSpec  = 0.95;
cfg.bootN       = 2000;
cfg.alpha       = 0.05;
end