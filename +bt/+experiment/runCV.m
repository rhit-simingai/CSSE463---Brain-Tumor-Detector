function results = runCV(modelFcn, source, opts)
arguments
    modelFcn function_handle
    source   (1,1) string
    opts.K            (1,1) double  = 5
    opts.Nested       (1,1) logical = true
    opts.NumSeeds     (1,1) double  = 3
    opts.MatchSlices  (1,1) logical = false
    opts.Tag          (1,1) string  = "untagged"
end
error("bt:experiment:notImplemented", "runCV -- step 4.");
end
