function [net, report] = freezeExcept(net, pattern, opts)
arguments
    net
    pattern (1,:) string = "res5"
    opts.IncludeNorm (1,1) logical = false
    opts.Verbose     (1,1) logical = true
end

L      = net.Learnables;
names  = string({net.Layers.Name});

blocks = regexp(pattern, "^res(\d+)$", "tokens", "once");
normPat = strings(1, 0);
for k = 1:numel(pattern)
    if ~isempty(blocks{k})
        normPat(end+1) = "bn" + string(blocks{k}{1});
    end
end

keepMask = false(height(L), 1);
isFc     = false(height(L), 1);
isNorm   = false(height(L), 1);

for i = 1:height(L)
    ln = string(L.Layer(i));

    keepMask(i) = any(contains(ln, pattern, IgnoreCase = true));

    if opts.IncludeNorm && ~isempty(normPat)
        isNorm(i) = any(contains(ln, normPat, IgnoreCase = true));
        keepMask(i) = keepMask(i) || isNorm(i);
    end

    idx = find(names == ln, 1);
    if ~isempty(idx)
        isFc(i) = isa(net.Layers(idx), "nnet.cnn.layer.FullyConnectedLayer");
    end
    keepMask(i) = keepMask(i) || isFc(i);
end

for i = 1:height(L)
    if ~keepMask(i)
        net = setLearnRateFactor(net, string(L.Layer(i)), ...
                                 string(L.Parameter(i)), 0);
    end
end

report = struct( ...
    "trainable",   nnz(keepMask), ...
    "frozen",      nnz(~keepMask), ...
    "pattern",     pattern, ...
    "includeNorm", opts.IncludeNorm, ...
    "layers",      unique(string(L.Layer(keepMask)))');

if opts.Verbose
    fprintf("freezeExcept: %d learnable tensors trainable, %d frozen", ...
        report.trainable, report.frozen);
    if ~opts.IncludeNorm
        fprintf("  (normalisation layers frozen)");
    end
    fprintf("\n");
end
end