function r = dataRoot(name)
arguments
    name (1,1) string = ""
end

persistent cfg
if isempty(cfg)
    p = fullfile(bt.io.repoRoot(), "config", "paths.json");
    if ~isfile(p)
        error("bt:io:noPathsConfig", ...
            "config/paths.json not found. Run setup from the repo root first.");
    end
    cfg = jsondecode(fileread(p));
end

if name == ""
    r = cfg;
    return
end
if ~isfield(cfg, name)
    error("bt:io:unknownRoot", "No root named '%s' in config/paths.json.", name);
end
r = string(cfg.(name));
end
