classdef Cascade < handle
%CASCADE Detector + typer + one calibrated threshold.
%
%   TODO(step 7): implement predict.
%
%       score = Detector.predict(x)
%       if score < Tau  ->  "none"
%       else            ->  Typer.predict(x)
%
%   TWO RULES:
%   1. Tau is fitted on the DETECTOR'S VALIDATION FOLD at a target
%      specificity, saved as a run artefact, and never re-tuned against
%      anything the cascade is evaluated on.
%   2. The typer is never trained on detector outputs. The two components
%      are trained and validated independently, on different datasets, and
%      only composed here. This is the whole point of the design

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

        function obj = calibrate(obj, Xval, yval) %#ok<INUSD>
            error("bt:models:notImplemented", "Cascade.calibrate -- step 7.");
        end

        function labels = predict(obj, X) %#ok<INUSD>
            error("bt:models:notImplemented", "Cascade.predict -- step 7.");
        end
    end
end