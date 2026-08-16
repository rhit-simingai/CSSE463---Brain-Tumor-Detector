function [auc, mdl] = positionProbe(T, opts)
arguments
    T table
    opts.Verbose (1,1) logical = true
end

if ~ismember("relPos", string(T.Properties.VariableNames))
    error("bt:ctrl:noRelPos", "Manifest has no relPos column.");
end

ok = ~isnan(T.relPos);
if nnz(ok) < 20
    error("bt:ctrl:tooFewRows", "Not enough rows with relPos.");
end

x = T.relPos(ok);
y = double(T.tumorFrac(ok) > 0);

if numel(unique(y)) < 2
    error("bt:ctrl:oneClass", "relPos probe needs both classes.");
end

mdl = fitglm(x, y, "Distribution", "binomial");
s   = mdl.Fitted.Response;
[~, ~, ~, auc] = perfcurve(y, s, 1);
auc = max(auc, 1 - auc);

if opts.Verbose
    fprintf("positionProbe: AUC = %.4f over %d slices\n", auc, numel(y));
    if auc > 0.60
        fprintf(2, "  WARNING: slice position alone separates the classes.\n");
        fprintf(2, "  Stage-1 results on unmatched negatives are inflated.\n");
    end
end
end