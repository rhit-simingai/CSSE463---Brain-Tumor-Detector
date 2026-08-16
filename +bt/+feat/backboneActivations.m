function F = backboneActivations(X, opts)
arguments
    X
    opts.Backbone  (1,1) string = "resnet18"
    opts.Layer     (1,1) string = "pool5"
    opts.Grid      (1,1) double = 0
    opts.MiniBatch (1,1) double = 64
    opts.Net                    = []
end

if isempty(opts.Net)
    net = imagePretrainedNetwork(opts.Backbone);
else
    net = opts.Net;
end

if ndims(X) == 2
    X = reshape(X, size(X,1), size(X,2), 1);
end
[h, w, n] = size(X);

sz = net.Layers(1).InputSize;
if h ~= sz(1) || w ~= sz(2)
    error("bt:feat:sizeMismatch", ...
        "cache is %dx%d but %s expects %dx%d.", h, w, opts.Backbone, sz(1), sz(2));
end

X4 = repmat(reshape(single(X), h, w, 1, n), 1, 1, 3, 1);
X4 = X4 / 255;

mu  = reshape(single([0.485 0.456 0.406]), 1, 1, 3);
sig = reshape(single([0.229 0.224 0.225]), 1, 1, 3);
X4  = (X4 - mu) ./ sig;

A = minibatchpredict(net, X4, ...
        Outputs           = opts.Layer, ...
        MiniBatchSize     = opts.MiniBatch, ...
        InputDataFormats  = "SSCB");

if opts.Grid > 0
    if ndims(A) ~= 4
        error("bt:feat:notSpatial", ...
            "Grid pooling needs a 4-D SSCB activation; layer '%s' returned %d-D. " + ...
            "Use a pre-pooling layer such as res5b_relu.", opts.Layer, ndims(A));
    end
    g = opts.Grid;
    [hf, wf, ch, nb] = size(A);
    if nb ~= n
        error("bt:feat:batchMismatch", ...
            "activation batch is %d but input had %d slices.", nb, n);
    end

    ri = min(floor((0:hf-1) / (hf/g)), g-1) + 1;
    ci = min(floor((0:wf-1) / (wf/g)), g-1) + 1;

    F = zeros(n, g*g*ch, "single");
    for a = 1:g
        for b = 1:g
            blk = A(ri == a, ci == b, :, :);
            m   = reshape(mean(mean(blk, 1), 2), ch, nb);
            off = ((a-1)*g + (b-1)) * ch;
            F(:, off+1 : off+ch) = m';
        end
    end
else
    if ndims(A) == 4
        A = reshape(mean(mean(A, 1), 2), size(A,3), size(A,4));
        F = A';
    else
        F = squeeze(A);
        if size(F, 1) ~= n
            F = F';
        end
    end
end

F = double(F);
end