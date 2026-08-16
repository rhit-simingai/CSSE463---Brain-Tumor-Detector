function F = loadFeatures(source, opts)
arguments
    source         (1,1) string
    opts.Backbone  (1,1) string  = "resnet18"
    opts.Layer     (1,1) string  = "pool5"
    opts.Path      (1,1) string  = ""
    opts.Reset     (1,1) logical = false
end

persistent store
if isempty(store) || opts.Reset
    store = containers.Map("KeyType", "char", "ValueType", "any");
end

if opts.Path == ""
    p = fullfile(bt.io.dataRoot("cache"), ...
        sprintf("feat_%s_%s_%s.mat", source, opts.Backbone, opts.Layer));
else
    p = opts.Path;
end

if ~isfile(p)
    error("bt:io:noFeatures", ...
        "No feature cache at %s. Run s04_cache_features first.", p);
end

d   = dir(p);
key = char(p + "|" + string(d.datenum) + "|" + string(d.bytes));

if store.isKey(key)
    F = store(key);
    return
end

stale = store.keys;
for k = 1:numel(stale)
    if startsWith(stale{k}, char(p + "|"))
        remove(store, stale{k});
    end
end

S = load(p);
if ~isfield(S, "F")
    error("bt:io:badFeatures", "Feature cache %s has no variable F.", p);
end
F = S.F;
store(key) = F;
end