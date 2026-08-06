classdef MajorityModel < bt.models.Model
    properties
        Prior (1,:) double
    end

    methods
        function obj = MajorityModel(cfg)
            arguments
                cfg struct = struct()
            end
            obj.Config = cfg;
        end

        function obj = fit(obj, X, y)
            error("bt:models:notImplemented", "MajorityModel.fit -- step 4.");
        end

        function scores = predict(obj, X)
            error("bt:models:notImplemented", "MajorityModel.predict -- step 4.");
        end
    end
end
