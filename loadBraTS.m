function T = loadBraTS(opts)
%LOADBRATS Build manifest rows for the BraTS adult glioma training set.
%
%   T = bt.data.loadBraTS()
%   T = bt.data.loadBraTS(MaxCases=300, MinBrainFrac=0.05)
%
%   One row per axial slice that contains enough brain. Class is `glioma`
%   where the segmentation has any tumour voxel and `none` otherwise.
%
%   PATIENT IDENTITY. Case folders are BraTS-GLI-<5 digits>-<3 digits>,
%   where the trailing group is a TIMEPOINT, not a separate subject. Two
%   folders sharing the 5-digit id are the same patient and must share a
%   fold. The timepoint is stripped here so groupedPartition sees one id.
%
%   MaxCases exists because 1251 cases x ~110 usable slices is ~138k
%   manifest rows and a ~20 MB CSV, which stops being reviewable in a pull
%   request. 300 cases is ample for this project and keeps the index
%   around 5 MB. Cases are selected by sorted id, not at random, so the
%   subset is reproducible without storing a seed.
%
%   Only the TRAINING split carries public segmentation labels. Challenge
%   validation ground truth is withheld and test data is never released,
%   so point Root at the training directory.

arguments
    opts.Root         (1,1) string  = bt.io.dataRoot("brats")
    opts.MaxCases     (1,1) double  = 300
    opts.MinBrainFrac (1,1) double  = 0.05
    opts.Modality     (1,1) string  = "t1c"
end

root = opts.Root;
if ~isfolder(root)
    error("bt:data:noRoot", "BraTS root not found: %s", root);
end

d = dir(fullfile(root, "BraTS-GLI-*"));
d = d([d.isdir]);
if isempty(d)
    error("bt:data:emptyRoot", ...
        "No BraTS-GLI-* case folders under %s. Point Root at the " + ...
        "training directory, not the archive root.", root);
end

names = sort(string({d.name}'));
if numel(names) > opts.MaxCases
    fprintf("loadBraTS: capping %d cases at %d.\n", numel(names), opts.MaxCases);
    names = names(1:opts.MaxCases);
end

chunks = cell(numel(names), 1);
fprintf("loadBraTS: reading %d cases...\n", numel(names));

for i = 1:numel(names)
    cname   = names(i);
    segPath = fullfile(root, cname, cname + "-seg.nii.gz");
    imgPath = fullfile(root, cname, cname + "-" + opts.Modality + ".nii.gz");

    if ~isfile(segPath) || ~isfile(imgPath)
        warning("bt:data:missingCaseFile", "Skipping %s (missing seg or %s).", ...
            cname, opts.Modality);
        continue
    end

    seg = niftiread(segPath);
    img = niftiread(imgPath);
    nz  = size(seg, 3);

    % BraTS is skull-stripped, so background is exactly zero. No need to
    % run brainMask here, which keeps this loop cheap.
    brainCount = squeeze(sum(sum(img > 0, 1), 2));
    tumorCount = squeeze(sum(sum(seg > 0, 1), 2));

    bFrac = double(brainCount) / (size(img,1) * size(img,2));
    tFrac = double(tumorCount) ./ max(double(brainCount), 1);

    keep = find(bFrac >= opts.MinBrainFrac);
    if isempty(keep), continue; end

    m = numel(keep);
    tok = regexp(cname, "^(BraTS-GLI-\d{5})-(\d{3})$", "tokens", "once");
    if isempty(tok)
        warning("bt:data:badCaseName", "Unparsed case folder: %s", cname);
        continue
    end

    isTumor  = tFrac(keep) > 0;
    classStr = repmat("none", m, 1);
    classStr(isTumor) = "glioma";

    t = table();
    t.source    = repmat(categorical("brats"), m, 1);
    t.relpath   = repmat(fullfile(cname, cname + "-" + opts.Modality + ".nii.gz"), m, 1);
    t.patient   = repmat("brats_" + tok{1}, m, 1);
    t.key       = double(keep);
    t.class     = categorical(classStr, bt.data.classNames());
    t.plane     = repmat(categorical("axial", bt.data.planeNames()), m, 1);
    t.sliceIdx  = double(keep);
    t.nSlices   = repmat(double(nz), m, 1);
    t.relPos    = double(keep) / double(nz);
    t.tumorFrac = tFrac(keep);
    t.brainFrac = bFrac(keep);
    t.rows      = repmat(double(size(img,1)), m, 1);
    t.cols      = repmat(double(size(img,2)), m, 1);
    t.sha256    = strings(m, 1);

    chunks{i} = t;

    if mod(i, 25) == 0
        fprintf("  %d / %d\n", i, numel(names));
    end
end

chunks = chunks(~cellfun(@isempty, chunks));
if isempty(chunks)
    error("bt:data:noSlices", "No usable slices found under %s", root);
end
T = vertcat(chunks{:});

nPos = nnz(T.class == "glioma");
fprintf("loadBraTS: %d slices (%d tumour, %d tumour-free), %d patients.\n", ...
    height(T), nPos, height(T) - nPos, numel(unique(T.patient)));
end