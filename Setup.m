function setup()
%SETUP Put the repo on the MATLAB path and validate the local data config.
%   Run once per MATLAB session from the repo root:  setup
%   Creates config/paths.json from the template on first run and tells you
%   what to edit. Not supposed to interact with data but future refactoring
%   may change this

here = fileparts(mfilename("fullpath"));
addpath(here);
addpath(fullfile(here, "tools"));
addpath(fullfile(here, "scripts"));

cfgPath  = fullfile(here, "config", "paths.json");
tmplPath = fullfile(here, "config", "paths.template.json");

if ~isfile(cfgPath)
    copyfile(tmplPath, cfgPath);
    fprintf(2, "Created %s from the template.\n", cfgPath);
    fprintf(2, "Edit it to point at your local data, then run setup again.\n");
    return
end

raw = jsondecode(fileread(cfgPath));
required = ["cheng" "brats" "buda" "cache" "runs"];
missing  = required(~isfield(raw, required));
if ~isempty(missing)
    error("bt:setup:incompleteConfig", ...
        "config/paths.json is missing field(s): %s", strjoin(missing, ", "));
end

fprintf("brain-tumor-cascade ready.\n");
fprintf("MATLAB %s\n", version("-release"));
for f = required
    p = string(raw.(f));
    if isfolder(p)
        status = "ok";
    else
        status = "MISSING";
    end
    fprintf("  %-6s %-8s %s\n", f, status, p);
end

if canUseGPU()
    d = gpuDevice();
    fprintf("  gpu    ok       %s (%.1f GB)\n", d.Name, d.TotalMemory/1e9);
else
    fprintf("  gpu    none     training will run on CPU\n");
end
end