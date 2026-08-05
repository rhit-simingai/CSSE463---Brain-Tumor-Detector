function T = loadCheng(opts)
%LOADCHENG Build manifest rows for the Cheng / figshare brain tumor dataset.
%
%   T = bt.data.loadCheng()
%   T = bt.data.loadCheng(Root="...", Hash=true)
%
%   Each .mat holds a struct `cjdata` with fields:
%     label        1 = meningioma, 2 = glioma, 3 = pituitary
%     PID          patient id (char)
%     image        512x512 uint16, T1-weighted contrast-enhanced
%     tumorBorder  [y1 x1 y2 x2 ...] traced boundary
%     tumorMask    binary mask 
%
%   `plane` is NOT recorded per file. The dataset is roughly a third each
%   axial, coronal and sagittal, but the field does not exist in cjdata,
%   so it is emitted as "unknown". Fold stratification by plane is
%   therefore not possible for this dataset without hand labeling.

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
files = files(~strcmpi({files.name}, "cvind.mat"));   % CV indices, not data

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
        yx = reshape(b, 2, []);            % row 1 = y, row 2 = x
        tm = poly2mask(yx(2,:), yx(1,:), h, w);
    end

    bm = bt.prep.brainMask(img);

    relpath(i)   = string(erase(fp, root + filesep));
    patient(i)   = "cheng_" + string(cj.PID);
    classStr(i)  = labelNames(double(cj.label));
    tumorFrac(i) = nnz(tm & bm) / max(nnz(bm), 1);
    brainFrac(i) = nnz(bm) / numel(bm);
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
T.source    = repmat(categorical("cheng"), n, 1);
T.relpath   = relpath;
T.patient   = patient;
T.key       = nan(n, 1);            % single-slice files
T.class     = categorical(classStr, bt.data.classNames());
T.plane     = repmat(categorical("unknown", bt.data.planeNames()), n, 1);
T.sliceIdx  = nan(n, 1);
T.nSlices   = nan(n, 1);
T.relPos    = nan(n, 1);
T.tumorFrac = tumorFrac;
T.brainFrac = brainFrac;
T.rows      = rows;
T.cols      = cols;
T.sha256    = sha;

fprintf("loadCheng: %d slices, %d patients.\n", n, numel(unique(patient)));
end