function [acc, M] = sourceProbe(opts)
arguments
    opts.Sources  (1,:) string        = ["cheng" "buda"]
    opts.PerClass (1,1) double        = 600
    opts.Seed     (1,1) double        = 0
    opts.Config   struct              = bt.io.defaultConfig()
    opts.Verbose  (1,1) logical       = true
end

rng(opts.Seed, "twister");
cfg = opts.Config;

Xs = {};
ls = strings(0, 1);

for s = opts.Sources
    [X, ~, ~, ~] = bt.data.assembleSplit(s, 1, "all", ...
        K = cfg.K, Config = cfg);
    n = size(X, 3);
    take = min(opts.PerClass, n);
    pick = randperm(n, take);
    Xs{end+1} = X(:, :, pick);
    ls = [ls; repmat(s, take, 1)];
end

X = cat(3, Xs{:});
y = categorical(ls, opts.Sources);

nAll = size(X, 3);
p    = randperm(nAll);
X    = X(:, :, p);
y    = y(p);

nTr = round(0.7 * nAll);
mdl = bt.models.SvmModel(@bt.feat.handcrafted);
mdl = fit(mdl, X(:, :, 1:nTr), y(1:nTr));
sc  = predict(mdl, X(:, :, nTr+1:end));

M   = bt.eval.metrics(y(nTr+1:end), sc, string(categories(y))');
acc = M.accuracy;

if opts.Verbose
    fprintf("sourceProbe: accuracy = %.4f on %d held-out slices\n", ...
        acc, nAll - nTr);
    fprintf("  This is the residual source signature surviving harmonize.\n");
    fprintf("  Report it beside the cross-source drop, not instead of it.\n");
end
end