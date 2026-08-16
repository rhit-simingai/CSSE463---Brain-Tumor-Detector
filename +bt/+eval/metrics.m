function M = metrics(yTrue, scores, classNames, opts)
arguments
    yTrue      (:,1) categorical
    scores     double
    classNames (1,:) string = string(categories(yTrue))'
    opts.TargetSpec (1,1) double = 0.95
    opts.PosClass   (1,1) string = ""
end

nC = numel(classNames);
if size(scores, 2) ~= nC
    error("bt:eval:shapeMismatch", ...
        "scores has %d columns but %d classes given.", size(scores,2), nC);
end
if size(scores, 1) ~= numel(yTrue)
    error("bt:eval:rowMismatch", ...
        "scores has %d rows but %d labels given.", size(scores,1), numel(yTrue));
end
if any(~isfinite(scores(:)))
    error("bt:eval:nonFiniteScores", "scores contain NaN or Inf.");
end

cn = classNames(:);
[~, ix] = max(scores, [], 2);
yPred = categorical(cn(ix(:)), classNames);
yTrue = categorical(string(yTrue), classNames);

if any(isundefined(yTrue))
    error("bt:eval:unknownLabel", ...
        "yTrue contains labels outside [%s].", strjoin(classNames, ", "));
end

ord = categorical(classNames, classNames);
C = confusionmat(yTrue, yPred, Order = ord);

n     = sum(C(:));
tp    = diag(C)';
sup   = sum(C, 2)';
pred  = sum(C, 1);
fp    = pred - tp;
fn    = sup - tp;
tn    = n - tp - fp - fn;

sens = tp ./ max(sup, 1);
spec = tn ./ max(tn + fp, 1);
prec = tp ./ max(pred, 1);
f1   = 2 * prec .* sens ./ max(prec + sens, eps);

present = sup > 0;

M = struct();
M.classNames  = classNames;
M.confusion   = C;
M.support     = sup;
M.present     = present;
M.accuracy    = sum(tp) / n;
M.sensitivity = sens;
M.specificity = spec;
M.precision   = prec;
M.f1          = f1;
M.macroF1     = mean(f1(present));
M.balancedAcc = mean(sens(present));
M.n           = n;

if nC == 2
    if opts.PosClass == ""
        pos = classNames(end);
    else
        pos = opts.PosClass;
    end
    pcol = find(classNames == pos, 1);
    if isempty(pcol)
        error("bt:eval:noPosClass", ...
            "PosClass '%s' is not in [%s].", pos, strjoin(classNames, ", "));
    end

    s   = scores(:, pcol);
    lab = cellstr(string(yTrue));
    pc  = char(pos);

    M.posClass = pos;

    if numel(unique(lab)) < 2
        M.auc = NaN; M.prauc = NaN;
        M.roc = struct("fpr", [], "tpr", [], "thr", []);
        M.pr  = struct("recall", [], "precision", []);
        M.sensAtSpec = NaN; M.threshAtSpec = NaN;
        M.targetSpec = opts.TargetSpec;
        return
    end

    [fpr, tpr, thr, auc] = perfcurve(lab, s, pc);
    [rc, pr, ~, prauc]   = perfcurve(lab, s, pc, ...
                              XCrit = "reca", YCrit = "prec");

    M.auc   = auc;
    M.prauc = prauc;
    M.roc   = struct("fpr", fpr, "tpr", tpr, "thr", thr);
    M.pr    = struct("recall", rc, "precision", pr);

    ok = (1 - fpr) >= opts.TargetSpec;
    if any(ok)
        best = max(tpr(ok));
        j = find(ok & tpr >= best - eps(best), 1);
        M.sensAtSpec   = tpr(j);
        M.threshAtSpec = thr(j);
        M.specAtThresh = 1 - fpr(j);
    else
        M.sensAtSpec   = NaN;
        M.threshAtSpec = NaN;
        M.specAtThresh = NaN;
    end
    M.targetSpec = opts.TargetSpec;
end
end