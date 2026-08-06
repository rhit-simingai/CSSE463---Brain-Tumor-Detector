function [X, y, patient, info] = assembleSplit(source, fold, role, opts)
arguments
    source (1,1) string
    fold   (1,1) double
    role   (1,1) string {mustBeMember(role, ["train" "val" "test"])}
    opts.K           (1,1) double  = 5
    opts.MatchSlices (1,1) logical = false
    opts.Seed        (1,1) double  = 0
end
error("bt:data:notImplemented", "assembleSplit -- step 3.");
end
