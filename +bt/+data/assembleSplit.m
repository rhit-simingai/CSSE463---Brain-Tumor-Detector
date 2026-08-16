function [X, y, patient, info] = assembleSplit(source, fold, role, opts)
arguments
    source (1,1) string
    fold   (1,1) double {mustBeInteger, mustBePositive}
    role   (1,1) string {mustBeMember(role, ["train" "val" "test" "all"])}
    opts.K            (1,1) double  = 5
    opts.MatchSlices  (1,1) logical = false
    opts.Binarize     (1,1) logical = false
    opts.Seed         (1,1) double  = 0
    opts.Config       struct        = bt.io.defaultConfig()
    opts.Manifest     table         = table()
    opts.CachePath    (1,1) string  = ""
    opts.Quality      (1,1) logical = true
end

cfg = opts.Config;

if isempty(opts.Manifest)
    T = bt.data.loadManifest(source);
else
    T = opts.Manifest;
    if ~ismember("row", string(T.Properties.VariableNames))
        T.row = (1:height(T))';
    end
end

nAll = height(T);

emptyReport = table(0, 0, 0, 0, ...
    VariableNames=["degenerate" "maskFail" "ambiguous" "dropped"]);

if opts.Quality
    [qc, qrep] = bt.data.qualityMask(T, cfg);
    if width(qrep) ~= width(emptyReport)
        qrep = emptyReport;
    end
else
    qc   = true(nAll, 1);
    qrep = emptyReport;
end

K = opts.K;
if fold < 1 || fold > K
    error("bt:data:badFold", "fold %d outside 1..%d", fold, K);
end
valFold = mod(fold - 2, K) + 1;

switch role
    case "test",  roleM = T.fold == fold;
    case "val",   roleM = T.fold == valFold;
    case "train", roleM = T.fold ~= fold & T.fold ~= valFold;
    case "all",   roleM = true(nAll, 1);
end

base = qc & roleM;

if opts.MatchSlices
    idx  = find(base);
    if isempty(idx)
        error("bt:data:emptyBeforeMatch", ...
            "source=%s fold=%d role=%s has no rows to match.", source, fold, role);
    end
    Tsub = T(idx, :);
    [sel, mrep] = bt.data.matchSlicePosition(Tsub, ...
              NBins = cfg.matchBins, ...
              Ratio = cfg.matchRatio, ...
              Guard = cfg.guardSlices, ...
              Seed  = opts.Seed + 1000 * fold);
    rows = idx(sel);
else
    rows = find(base);
    mrep = table();
end

if isempty(rows)
    error("bt:data:emptySplit", ...
        "source=%s fold=%d role=%s selected no rows.", source, fold, role);
end

Xall = bt.io.loadCache(source, Size=cfg.inputSize, Path=opts.CachePath);
if size(Xall, 3) < max(T.row)
    error("bt:data:cacheMismatch", ...
        "cache has %d slices but manifest references row %d.", ...
        size(Xall,3), max(T.row));
end
if isempty(opts.Manifest) && size(Xall, 3) ~= nAll
    error("bt:data:cacheMismatch", ...
        "cache has %d slices but manifest has %d rows.", size(Xall,3), nAll);
end

X       = Xall(:, :, T.row(rows));
patient = T.patient(rows);
y       = T.class(rows);

if opts.Binarize
    b = repmat("tumor", numel(y), 1);
    b(y == "none") = "none";
    y = categorical(b, ["none" "tumor"]);
    if numel(unique(y)) < 2 && role ~= "all"
        warning("bt:data:oneClassSplit", ...
            "source=%s fold=%d role=%s has only one class.", source, fold, role);
    end
else
    y = removecats(y);
end

info = struct();
info.source     = source;
info.fold       = fold;
info.valFold    = valFold;
info.role       = role;
info.nManifest  = nAll;
info.nSelected  = numel(rows);
info.nPatients  = numel(unique(patient));
info.quality    = qrep;
info.matchRep   = mrep;
info.matched    = opts.MatchSlices;
info.rows       = rows;
info.classCount = countcats(y)';
info.classNames = string(categories(y))';
end