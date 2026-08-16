classdef MajorityModel < bt.models.Model
    properties
        Prior (1,:) double = []
    end

    methods
        function obj = MajorityModel(cfg)
            arguments
                cfg struct = struct()
            end
            obj.Config = cfg;
        end

        function obj = fit(obj, X, y)
            obj.ClassNames = string(categories(y))';
            c = countcats(y)';
            obj.Prior = c / sum(c);
        end

        function scores = predict(obj, X)
            if isempty(obj.Prior)
                error("bt:models:notFitted", "MajorityModel.predict before fit.");
            end
            n = size(X, 3);
            scores = repmat(obj.Prior, n, 1);
        end
    end
end