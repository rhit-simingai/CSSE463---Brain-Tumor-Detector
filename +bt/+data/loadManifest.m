function T = loadManifest(source, opts)
arguments
    source (1,1) string
    opts.Path (1,1) string = ""
end

if opts.Path == ""
    p = fullfile(bt.io.repoRoot(), "index", "manifest_" + source + ".csv");
else
    p = opts.Path;
end

if ~isfile(p)
    error("bt:data:noManifest", ...
        "No manifest at %s. Run s01_build_manifest first.", p);
end

T = readtable(p, TextType="string", VariableNamingRule="preserve");

T.source  = categorical(T.source);
T.class   = categorical(string(T.class), bt.data.classNames());
T.plane   = categorical(string(T.plane), bt.data.planeNames());
T.patient = string(T.patient);
T.relpath = string(T.relpath);

if ismember("institution", string(T.Properties.VariableNames))
    T.institution = categorical(T.institution);
end
if ismember("sha256", string(T.Properties.VariableNames))
    T.sha256 = string(T.sha256);
end

T.row = (1:height(T))';
end