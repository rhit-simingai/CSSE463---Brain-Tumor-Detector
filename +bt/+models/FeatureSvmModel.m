classdef FeatureSvmModel < bt.models.Model
    properties
        Mdl
        Lookup function_handle
        Mu  (1,:) double = []
        Sig (1,:) double = []
    end

    methods
        function obj = FeatureSvmModel(lookup, cfg)
            arguments
                lookup function_handle
                cfg struct = struct()
            end
            obj.Lookup = lookup;
            if ~isfield(cfg, "KernelScale"),    cfg.KernelScale    = "auto"; end
            if ~isfield(cfg, "BoxConstraint"),  cfg.BoxConstraint  = 1;      end
            if ~isfield(cfg, "KernelFunction"), cfg.KernelFunction = "rbf";  end
            obj.Config = cfg;
        end

        function obj = fit(obj, rows, y)
            F = double(obj.Lookup(rows));
            obj.Mu  = mean(F, 1);
            obj.Sig = std(F, 0, 1);
            obj.Sig(obj.Sig < 1e-8) = 1;
            F = (F - obj.Mu) ./ obj.Sig;

            if numel(categories(y)) == 2
                obj.Mdl = fitcsvm(F, y, ...
                    KernelFunction = obj.Config.KernelFunction, ...
                    KernelScale    = obj.Config.KernelScale, ...
                    BoxConstraint  = obj.Config.BoxConstraint, ...
                    Standardize    = false);
                obj.Mdl = fitPosterior(obj.Mdl);
            else
                t = templateSVM(KernelFunction = obj.Config.KernelFunction, ...
                                KernelScale    = obj.Config.KernelScale, ...
                                BoxConstraint  = obj.Config.BoxConstraint, ...
                                Standardize    = false);
                obj.Mdl = fitcecoc(F, y, Learners = t, FitPosterior = true);
            end
            obj.ClassNames = string(obj.Mdl.ClassNames)';
        end

        function scores = predict(obj, rows)
            if isempty(obj.Mdl)
                error("bt:models:notFitted", "FeatureSvmModel.predict before fit.");
            end
            F = double(obj.Lookup(rows));
            F = (F - obj.Mu) ./ obj.Sig;
            [~, scores] = predict(obj.Mdl, F);
        end
    end
end