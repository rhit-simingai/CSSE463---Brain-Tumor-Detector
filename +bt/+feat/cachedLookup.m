function fcn = cachedLookup(source, opts)
arguments
    source         (1,1) string
    opts.Backbone  (1,1) string = "resnet18"
    opts.Layer     (1,1) string = "pool5"
end

F = bt.io.loadFeatures(source, Backbone=opts.Backbone, Layer=opts.Layer);
fcn = @(rows) F(rows, :);
end