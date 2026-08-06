function [lo, hi] = bootstrapCI(fn, yTrue, scores, opts)
arguments
    fn     function_handle
    yTrue  (:,1) categorical
    scores double
    opts.N       (1,1) double = 2000
    opts.Patient (:,1) string = strings(0,1)
    opts.Alpha   (1,1) double = 0.05
end
error("bt:eval:notImplemented", "bootstrapCI -- step 6.");
end
