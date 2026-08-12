function T = loadCheng(opts)
arguments
    opts.Root (1,1) string = bt.io.dataRoot("cheng")
    opts.Hash (1,1) logical = false
end

root = opts.Root;
if ~isfolder(root)
    error("bt:data:noRoot", "Cheng root not found: %s", root);
end

files = dir(fullfile(root, "**", "*.mat"));
files = files(~[files.isdir]);
files = files(~strcmpi({files.name}, "cvind.mat"));

if isempty(files)
    error("bt:data:emptyRoot", "No .mat files under %s", root);
end

n = numel(files);
labelNames = ["meningioma" "glioma" "pituitary"];

relpath   = strings(n, 1);
patient   = strings(n, 1);
classStr  = strings(n, 1);
tumorFrac = zeros(n, 1);
brainFrac = zeros(n, 1);
brainPix  = zeros(n, 1);
rows      = zeros(n, 1);
cols      = zeros(n, 1);
sha       = strings(n, 1);

fprintf("loadCheng: scanning %d files...\n", n);
for i = 1:n
    fp = fullfile(files(i).folder, files(i).name);
    S  = load(fp);
    if ~isfield(S, "cjdata")
        error("bt:data:badChengFile", "No cjdata struct in %s", fp);
    end
    cj = S.cjdata;

    img = double(cj.image);
    [h, w] = size(img);

    if isfield(cj, "tumorMask") && ~isempty(cj.tumorMask)
        tm = logical(cj.tumorMask);
    else
        b  = double(cj.tumorBorder(:));
        yx = reshape(b, 2, []);
        tm = poly2mask(yx(2,:), yx(1,:), h, w);
    end

    bm = bt.prep.brainMask(img);

    rp = erase(string(fp), root + filesep);
    if strlength(rp) == strlength(fp)
        rp = erase(string(fp), replace(root, "/", filesep) + filesep);
    end
    relpath(i) = replace(rp, "\", "/");

    patient(i)   = "cheng_" + string(cj.PID);
    classStr(i)  = labelNames(double(cj.label));
    brainPix(i)  = nnz(bm);
    tumorFrac(i) = nnz(tm & bm) / max(brainPix(i), 1);
    brainFrac(i) = brainPix(i) / numel(bm);
    rows(i)      = h;
    cols(i)      = w;

    if opts.Hash
        sha(i) = bt.io.hashFile(fp);
    end

    if mod(i, 500) == 0
        fprintf("  %d / %d\n", i, n);
    end
end

T = table();
T.source      = repmat(categorical("cheng"), n, 1);
T.relpath     = relpath;
T.patient     = patient;
T.institution = repmat(categorical("nanfang_tianjin"), n, 1);
T.key         = nan(n, 1);
T.class       = categorical(classStr, bt.data.classNames());
T.plane       = repmat(categorical("unknown", bt.data.planeNames()), n, 1);
T.sliceIdx    = nan(n, 1);
T.nSlices     = nan(n, 1);
T.relPos      = nan(n, 1);
T.tumorFrac   = tumorFrac;
T.brainFrac   = brainFrac;
T.brainPix    = brainPix;
T.rows        = rows;
T.cols        = cols;
T.sha256      = sha;

fprintf("loadCheng: %d slices, %d patients.\n", n, numel(unique(patient)));
end