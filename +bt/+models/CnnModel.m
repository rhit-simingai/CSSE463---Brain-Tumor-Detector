classdef CnnModel < bt.models.Model
    properties
        Net
        InputSize (1,1) double = 224
    end

    methods
        function obj = CnnModel(cfg)
            arguments
                cfg struct = struct()
            end
            obj.Config = cfg;
        end

        function obj = fit(obj, X, y)
            error("bt:models:notImplemented", "CnnModel.fit -- step 6.");
        end

        function scores = predict(obj, X)
            error("bt:models:notImplemented", "CnnModel.predict -- step 6.");
        end
    end
end
