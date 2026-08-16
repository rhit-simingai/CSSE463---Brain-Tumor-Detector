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

[~, pi] = max(scores, [], 2);
yPred = categorical(classNames(pi)', classNames);
yTrue = categorical(string(yTrue), classNames);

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

M = struct();
M.classNames  = classNames;
M.confusion   = C;
M.support     = sup;
M.accuracy    = sum(tp) / n;
M.sensitivity = sens;
M.specificity = spec;
M.precision   = prec;
M.f1          = f1;
M.macroF1     = mean(f1);
M.balancedAcc = mean(sens);
M.n           = n;

if nC == 2
    if opts.PosClass == ""
        pos = classNames(end);
    else
        pos = opts.PosClass;
    end
    pcol = find(classNames == pos, 1);
    s    = scores(:, pcol);
    lab  = cellstr(string(yTrue));
    pc   = char(pos);

    [fpr, tpr, thr, auc] = perfcurve(lab, s, pc);
    [rc, pr, ~, prauc]   = perfcurve(lab, s, pc, ...
                              XCrit = "reca", YCrit = "prec");

    M.posClass = pos;
    M.auc      = auc;
    M.prauc    = prauc;
    M.roc      = struct("fpr", fpr, "tpr", tpr, "thr", thr);
    M.pr       = struct("recall", rc, "precision", pr);

    ok = (1 - fpr) >= opts.TargetSpec;
    if any(ok)
        M.sensAtSpec  = max(tpr(ok));
        j             = find(ok & tpr == M.sensAtSpec, 1);
        M.threshAtSpec = thr(j);
    else
        M.sensAtSpec   = NaN;
        M.threshAtSpec = NaN;
    end
    M.targetSpec = opts.TargetSpec;
end
end