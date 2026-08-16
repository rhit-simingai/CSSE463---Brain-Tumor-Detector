function net = freezeExcept(net, pattern)
arguments
    net
    pattern (1,:) string = "res5"
end

L      = net.Learnables;
names  = string({net.Layers.Name});
kept   = 0;
frozen = 0;

for i = 1:height(L)
    ln = string(L.Layer(i));
    pn = string(L.Parameter(i));

    keep = any(contains(ln, pattern, IgnoreCase = true));
    if ~keep
        idx = find(names == ln, 1);
        if ~isempty(idx)
            keep = isa(net.Layers(idx), "nnet.cnn.layer.FullyConnectedLayer");
        end
    end

    if keep
        kept = kept + 1;
    else
        net = setLearnRateFactor(net, ln, pn, 0);
        frozen = frozen + 1;
    end
end

fprintf("freezeExcept: %d learnable tensors trainable, %d frozen\n", ...
    kept, frozen);
end