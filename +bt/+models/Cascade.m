classdef Cascade < handle
    properties
        Detector bt.models.Model
        Typer    bt.models.Model
        Tau      (1,1) double = NaN
        TargetSpecificity (1,1) double = 0.95
    end

    methods
        function obj = Cascade(detector, typer)
            obj.Detector = detector;
            obj.Typer    = typer;
        end

        function obj = calibrate(obj, Xval, yval)
            error("bt:models:notImplemented", "Cascade.calibrate -- step 7.");
        end

        function labels = predict(obj, X)
            error("bt:models:notImplemented", "Cascade.predict -- step 7.");
        end
    end
end
