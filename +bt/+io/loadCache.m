function X = loadCache(source, opts)
arguments
    source        (1,1) string
    opts.Size     (1,1) double  = 224
    opts.Path     (1,1) string  = ""
    opts.Reset    (1,1) logical = false
end

persistent store
if isempty(store) || opts.Reset
    store = containers.Map("KeyType", "char", "ValueType", "any");
end

if opts.Path == ""
    p = fullfile(bt.io.dataRoot("cache"), ...
                 sprintf("cache_%s_%d.mat", source, opts.Size));
else
    p = opts.Path;
end

if ~isfile(p)
    error("bt:io:noCache", ...
        "No cache at %s. Run s02_cache_images first.", p);
end

d   = dir(p);
key = char(p + "|" + string(d.datenum) + "|" + string(d.bytes));

if store.isKey(key)
    X = store(key);
    return
end

old = store.keys;
if ~isempty(old)
    remove(store, old);
end

S = load(p);
if ~isfield(S, "X")
    error("bt:io:badCache", "Cache %s has no variable X.", p);
end
X = S.X;
store(key) = X;
end