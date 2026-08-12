function T = buildManifest(opts)
arguments
    opts.Sources (1,:) string  = ["cheng" "buda"]
    opts.K       (1,1) double  = 5
    opts.Seed    (1,1) double  = 0
    opts.Version (1,1) double  = 1
    opts.Write   (1,1) logical = true
    opts.Hash    (1,1) logical = false
end

idxDir = fullfile(bt.io.repoRoot(), "index");
if ~isfolder(idxDir), mkdir(idxDir); end
parts = cell(1, numel(opts.Sources));

for i = 1:numel(opts.Sources)
    s = opts.Sources(i);
    switch s
        case "cheng", t = bt.data.loadCheng(Hash=opts.Hash);
        case "brats", t = bt.data.loadBraTS();
        case "buda",  t = bt.data.loadBuda();
        otherwise
            error("bt:data:unknownSource", "Unknown source '%s'.", s);
    end

    t = sortrows(t, ["patient" "key" "relpath"]);
    [t.fold, info] = bt.data.groupedPartition(t.patient, t.class, ...
                                              K=opts.K, Seed=opts.Seed);

    fprintf("\n%s fold summary:\n", upper(s));
    disp(info);

    if opts.Write
        p = fullfile(idxDir, "manifest_" + s + ".csv");
        writetable(t, p, FileType="text", Delimiter=",");
        fprintf("wrote %s (%d rows)\n", p, height(t));
    end

    parts{i} = t;
end

T = vertcat(parts{:});
T = sortrows(T, ["source" "patient" "key" "relpath"]);

if opts.Write
   folds = table(string(T.source), string(T.patient), T.fold, ...
                  VariableNames=["source" "patient" "fold"]);
    folds = unique(folds, "rows");
    folds = sortrows(folds, ["source" "patient"]);
    fp = fullfile(idxDir, sprintf("folds_v%d.csv", opts.Version));
    if isfile(fp)
        error("bt:data:foldsExist", ...
            "%s already exists. Bump Version instead of overwriting a " + ...
            "frozen fold assignment.", fp);
    end
    writetable(folds, fp, FileType="text", Delimiter=",");
    fprintf("wrote %s (%d patients, K=%d, seed=%d)\n", ...
        fp, height(folds), opts.K, opts.Seed);
end
end
