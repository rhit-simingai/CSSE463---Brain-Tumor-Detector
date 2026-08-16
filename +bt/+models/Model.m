classdef (Abstract) Model < handle
    properties
        ClassNames (1,:) string
        Config     struct
    end

    methods (Abstract)
        obj    = fit(obj, X, y)
        scores = predict(obj, X)
    end

    methods
        function obj = setValidation(obj, X, y)
        end

        function s = summary(obj)
            s = struct("class", class(obj), "classes", obj.ClassNames, ...
                       "config", obj.Config);
        end
    end
end