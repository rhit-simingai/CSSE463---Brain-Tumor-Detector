classdef Cascade < handle
    properties
        Detector
        Typer
        Tau (1,1) double = NaN
        TargetSpecificity (1,1) double = 0.95
        DetectorClasses (1,:) string
        TyperClasses    (1,:) string
        PosClass (1,1) string = "tumor"
        NegClass (1,1) string = "none"
        Calibration struct = struct()
    end

    methods
        function obj = Cascade(detector, typer, targetSpec)
            arguments
                detector
                typer
                targetSpec (1,1) double = 0.95
            end

            if isempty(detector.ClassNames)
                error("bt:models:detectorNotFitted", "Detector is not fitted.");
            end
            if isempty(typer.ClassNames)
                error("bt:models:typerNotFitted", "Typer is not fitted.");
            end

            obj.Detector = detector;
            obj.Typer    = typer;
            obj.TargetSpecificity = targetSpec;
            obj.DetectorClasses = detector.ClassNames(:)';
            obj.TyperClasses    = typer.ClassNames(:)';

            if numel(obj.DetectorClasses) ~= 2
                error("bt:models:detectorNotBinary", ...
                    "Detector must be binary; it has %d classes.", ...
                    numel(obj.DetectorClasses));
            end
            if ~any(obj.DetectorClasses == obj.PosClass)
                error("bt:models:noPosClass", ...
                    "Detector classes [%s] lack '%s'.", ...
                    strjoin(obj.DetectorClasses, ", "), obj.PosClass);
            end
            if ~any(obj.DetectorClasses == obj.NegClass)
                error("bt:models:noNegClass", ...
                    "Detector classes [%s] lack '%s'.", ...
                    strjoin(obj.DetectorClasses, ", "), obj.NegClass);
            end
            if any(obj.TyperClasses == obj.NegClass)
                error("bt:models:typerHasNone", ...
                    "Typer must not have a '%s' class.", obj.NegClass);
            end
            if ~all(ismember(obj.TyperClasses, bt.data.classNames()))
                error("bt:models:unknownTyperClass", ...
                    "Typer classes [%s] are not all canonical.", ...
                    strjoin(obj.TyperClasses, ", "));
            end
        end

        function s = detectorScore(obj, sc)
            pc = find(obj.DetectorClasses == obj.PosClass, 1);
            if isempty(pc)
                error("bt:models:noPosColumn", "No '%s' column.", obj.PosClass);
            end
            if size(sc, 2) ~= numel(obj.DetectorClasses)
                error("bt:models:scoreWidth", ...
                    "Detector returned %d columns for %d classes.", ...
                    size(sc,2), numel(obj.DetectorClasses));
            end
            s = sc(:, pc);
            s = s(:);
        end

        function obj = calibrate(obj, Xval, yval)
            arguments
                obj
                Xval
                yval (:,1) categorical
            end

            lab = string(yval);
            if ~any(lab == obj.PosClass) || ~any(lab == obj.NegClass)
                error("bt:models:calibrationOneClass", ...
                    "Validation labels must contain both '%s' and '%s'.", ...
                    obj.NegClass, obj.PosClass);
            end

            sc = predict(obj.Detector, Xval);
            if size(sc, 1) ~= numel(yval)
                error("bt:models:scoreRows", ...
                    "Detector returned %d rows for %d labels.", ...
                    size(sc,1), numel(yval));
            end

            M = bt.eval.metrics(yval, sc, obj.DetectorClasses, ...
                    TargetSpec = obj.TargetSpecificity, PosClass = obj.PosClass);

            if ~isfield(M, "threshAtSpec") || isnan(M.threshAtSpec)
                error("bt:models:noThreshold", ...
                    "No threshold reaches specificity %.2f on validation.", ...
                    obj.TargetSpecificity);
            end

            obj.Tau = M.threshAtSpec;

            s   = obj.detectorScore(sc);
            det = s >= obj.Tau;

            obj.Calibration = struct( ...
                "tau",                 obj.Tau, ...
                "targetSpecificity",   obj.TargetSpecificity, ...
                "achievedSpecificity", mean(~det(lab == obj.NegClass)), ...
                "achievedSensitivity", mean(det(lab == obj.PosClass)), ...
                "valAuc",              M.auc, ...
                "nVal",                numel(yval), ...
                "scoreMin",            min(s), ...
                "scoreMedian",         median(s), ...
                "scoreMax",            max(s));
        end

        function [labels, detScore, typScore] = predict(obj, X, tau)
            arguments
                obj
                X
                tau (1,1) double = NaN
            end

            if isnan(tau)
                tau = obj.Tau;
            end
            if isnan(tau)
                error("bt:models:notCalibrated", "Cascade.predict before calibrate.");
            end

            detScore = obj.detectorScore(predict(obj.Detector, X));
            typScore = predict(obj.Typer, X);

            if size(typScore, 1) ~= numel(detScore)
                error("bt:models:rowMismatch", ...
                    "Detector gave %d rows, typer gave %d.", ...
                    numel(detScore), size(typScore, 1));
            end

            labels = obj.relabel(detScore, typScore, tau);
        end

        function labels = relabel(obj, detScore, typScore, tau)
            arguments
                obj
                detScore (:,1) double
                typScore double
                tau (1,1) double
            end

            if size(typScore, 2) ~= numel(obj.TyperClasses)
                error("bt:models:typerWidth", ...
                    "Typer returned %d columns for %d classes.", ...
                    size(typScore,2), numel(obj.TyperClasses));
            end

            [~, ti] = max(typScore, [], 2);
            tc  = obj.TyperClasses(:);
            lab = tc(ti(:));
            lab = lab(:);

            lab(detScore < tau) = obj.NegClass;
            labels = categorical(lab, bt.data.classNames());
        end
    end
end