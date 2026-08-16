classdef SvmModel < bt.models.Model
    properties
        Mdl
        FeatureFcn function_handle = @(X) X
        Mu  (1,:) double = []
        Sig (1,:) double = []
    end

    methods
        function obj = SvmModel(featureFcn, cfg)
            arguments
                featureFcn function_handle = @bt.feat.handcrafted
                cfg struct = struct()
            end
            obj.FeatureFcn = featureFcn;
            if ~isfield(cfg, "KernelScale"),   cfg.KernelScale   = "auto"; end
            if ~isfield(cfg, "BoxConstraint"), cfg.BoxConstraint = 1;      end
            if ~isfield(cfg, "KernelFunction"),cfg.KernelFunction= "rbf";  end
            obj.Config = cfg;
        end

        function obj = fit(obj, X, y)
            F = double(obj.FeatureFcn(X));
            obj.Mu  = mean(F, 1);
            obj.Sig = std(F, 0, 1);
            obj.Sig(obj.Sig < 1e-8) = 1;
            F = (F - obj.Mu) ./ obj.Sig;

            t = templateSVM(KernelFunction = obj.Config.KernelFunction, ...
                            KernelScale    = obj.Config.KernelScale, ...
                            BoxConstraint  = obj.Config.BoxConstraint, ...
                            Standardize    = false);

            if numel(categories(y)) == 2
                obj.Mdl = fitcsvm(F, y, ...
                    KernelFunction = obj.Config.KernelFunction, ...
                    KernelScale    = obj.Config.KernelScale, ...
                    BoxConstraint  = obj.Config.BoxConstraint, ...
                    Standardize    = false);
                obj.Mdl = fitPosterior(obj.Mdl);
            else
                obj.Mdl = fitcecoc(F, y, Learners = t, FitPosterior = true);
            end
            obj.ClassNames = string(obj.Mdl.ClassNames)';
        end

        function scores = predict(obj, X)
            if isempty(obj.Mdl)
                error("bt:models:notFitted", "SvmModel.predict before fit.");
            end
            F = double(obj.FeatureFcn(X));
            F = (F - obj.Mu) ./ obj.Sig;
            [~, scores] = predict(obj.Mdl, F);
        end
    end
end