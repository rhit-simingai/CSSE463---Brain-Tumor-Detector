function p = resolve(T)
arguments
    T table
end

mustHave = ["source" "relpath"];
missing  = mustHave(~ismember(mustHave, string(T.Properties.VariableNames)));
if ~isempty(missing)
    error("bt:io:badManifest", "Manifest is missing column(s): %s", ...
        strjoin(missing, ", "));
end

src = string(T.source);
rel = string(T.relpath);
p   = strings(height(T), 1);

for s = unique(src)'
    sel    = (src == s);
    p(sel) = fullfile(bt.io.dataRoot(s), rel(sel));
end
end
