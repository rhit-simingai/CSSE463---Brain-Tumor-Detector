classdef CnnModel < bt.models.Model
    properties
        Net
        TrainInfo
        ValX
        ValY
    end

    methods
        function obj = CnnModel(cfg)
            arguments
                cfg struct = struct()
            end
            d = bt.io.defaultConfig();
            f = ["inputSize" "backbone" "miniBatch" "maxEpochs" "patience" ...
                 "lrHead" "lrFineTune" "execEnv"];
            for k = f
                if ~isfield(cfg, k), cfg.(k) = d.(k); end
            end
            if ~isfield(cfg, "unfreeze"), cfg.unfreeze = "res5"; end
            if ~isfield(cfg, "augment"),  cfg.augment  = true;   end
            if ~isfield(cfg, "plots"),    cfg.plots    = "none";  end
            obj.Config = cfg;
        end

        function obj = setValidation(obj, X, y)
            obj.ValX = X;
            obj.ValY = y;
        end

        function obj = fit(obj, X, y)
            cfg = obj.Config;
            obj.ClassNames = string(categories(y))';
            nC = numel(obj.ClassNames);

            net = imagePretrainedNetwork(cfg.backbone, NumClasses = nC);
            net = bt.models.freezeExcept(net, cfg.unfreeze);

            X4 = bt.models.toFourD(X);
            sz = [cfg.inputSize cfg.inputSize 3];

            if cfg.augment
                aug = imageDataAugmenter( ...
                    RandXReflection  = true, ...
                    RandRotation     = [-15 15], ...
                    RandXTranslation = [-22 22], ...
                    RandYTranslation = [-22 22], ...
                    RandScale        = [0.9 1.1]);
                tds = augmentedImageDatastore(sz, X4, y, ...
                        DataAugmentation = aug);
            else
                tds = augmentedImageDatastore(sz, X4, y);
            end

            nBatch = max(1, floor(size(X4, 4) / cfg.miniBatch));

            common = { ...
                "MiniBatchSize",        cfg.miniBatch, ...
                "MaxEpochs",            cfg.maxEpochs, ...
                "InitialLearnRate",     cfg.lrFineTune, ...
                "LearnRateSchedule",    "piecewise", ...
                "LearnRateDropFactor",  0.1, ...
                "LearnRateDropPeriod",  max(1, round(cfg.maxEpochs/2)), ...
                "Shuffle",              "every-epoch", ...
                "ExecutionEnvironment", cfg.execEnv, ...
                "Verbose",              true, ...
                "VerboseFrequency",     nBatch, ...
                "Plots",                cfg.plots};

            if ~isempty(obj.ValX)
                V4  = bt.models.toFourD(obj.ValX);
                vds = augmentedImageDatastore(sz, V4, obj.ValY);
                topts = trainingOptions("adam", common{:}, ...
                    ValidationData      = vds, ...
                    ValidationFrequency = nBatch, ...
                    ValidationPatience  = cfg.patience, ...
                    OutputNetwork       = "best-validation");
            else
                topts = trainingOptions("adam", common{:});
            end

            [obj.Net, obj.TrainInfo] = trainnet(tds, net, "crossentropy", topts);
        end

        function scores = predict(obj, X)
            if isempty(obj.Net)
                error("bt:models:notFitted", "CnnModel.predict before fit.");
            end
            X4 = single(bt.models.toFourD(X));
            scores = minibatchpredict(obj.Net, X4, ...
                MiniBatchSize        = obj.Config.miniBatch, ...
                InputDataFormats     = "SSCB", ...
                ExecutionEnvironment = obj.Config.execEnv);
            scores = double(scores);
        end
    end
end