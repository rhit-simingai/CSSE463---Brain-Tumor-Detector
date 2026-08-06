classdef SvmModel < bt.models.Model
    properties
        Mdl
        FeatureFcn function_handle = @(X) X
    end

    methods
        function obj = SvmModel(featureFcn, cfg)
            arguments
                featureFcn function_handle
                cfg struct = struct()
            end
            obj.FeatureFcn = featureFcn;
            obj.Config = cfg;
        end

        function obj = fit(obj, X, y)
            error("bt:models:notImplemented", "SvmModel.fit -- step 4.");
        end

        function scores = predict(obj, X)
            error("bt:models:notImplemented", "SvmModel.predict -- step 4.");
        end
    end
end
