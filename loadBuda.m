function T = loadBuda(opts)
%LOADBUDA Build manifest rows for the Buda LGG MRI segmentation dataset.
%
%   T = bt.data.loadBuda()
%
%   LICENSE: CC BY-NC-SA 4.0. NonCommercial conflicts with the MIT code
%   license and ShareAlike would propagate to any derivative committed to
%   this repo. Images, crops and cached arrays derived from this dataset
%   must NOT be committed. Manifest rows are metadata so they're safe to commit
%
%   Folders are per patient, for example TCGA_CS_4941_19960909, containing
%   <folder>_<n>.tif and <folder>_<n>_mask.tif. Images are 256x256x3
%   (pre-contrast, FLAIR, post-contrast). Masks are FLAIR abnormality 
%   so they are not directly comparable to BraTS labels.
%
%   Role here is the cross-source evaluation partner (E3), not training.
%   The 110 patients span five institutions, which also means we could do a check where we could leave one institution out

arguments
    opts.Root (1,1) string = bt.io.dataRoot("buda")
end

root = opts.Root;
if ~isfolder(root)
    error("bt:data:noRoot", "Buda root not found: %s", root);
end

d = dir(fullfile(root, "TCGA_*"));
d = d([d.isdir]);
if isempty(d)
    error("bt:data:emptyRoot", ...
        "No TCGA_* folders under %s. Point Root at kaggle_3m.", root);
end

chunks = cell(numel(d), 1);
fprintf("loadBuda: reading %d patients...\n", numel(d));

for i = 1:numel(d)
    pname = string(d(i).name);
    tifs  = dir(fullfile(root, pname, "*.tif"));
    tifs  = tifs(~contains({tifs.name}, "_mask"));
    if isempty(tifs), continue; end

    names = string({tifs.name}');
    idx   = cellfun(@(c) str2double(c{1}), ...
                    regexp(names, "_(\d+)\.tif$", "tokens", "once"));
    [idx, ord] = sort(idx);
    names = names(ord);

    m = numel(names);
    tFrac = zeros(m,1); bFrac = zeros(m,1);

    for j = 1:m
        img  = imread(fullfile(root, pname, names(j)));
        mfile = replace(names(j), ".tif", "_mask.tif");
        mp    = fullfile(root, pname, mfile);
        if isfile(mp)
            tm = imread(mp) > 0;
        else
            tm = false(size(img,1), size(img,2));
        end
        bm = bt.prep.brainMask(double(img(:,:,2)));   % FLAIR channel
        bFrac(j) = nnz(bm) / numel(bm);
        tFrac(j) = nnz(tm & bm) / max(nnz(bm), 1);
    end

    classStr = repmat("none", m, 1);
    classStr(tFrac > 0) = "glioma";

    t = table();
    t.source    = repmat(categorical("buda"), m, 1);
    t.relpath   = fullfile(pname, names);
    t.patient   = repmat("buda_" + pname, m, 1);
    t.key       = nan(m,1);
    t.class     = categorical(classStr, bt.data.classNames());
    t.plane     = repmat(categorical("axial", bt.data.planeNames()), m, 1);
    t.sliceIdx  = idx(:);
    t.nSlices   = repmat(double(m), m, 1);
    t.relPos    = idx(:) / double(m);
    t.tumorFrac = tFrac;
    t.brainFrac = bFrac;
    t.rows      = repmat(256, m, 1);
    t.cols      = repmat(256, m, 1);
    t.sha256    = strings(m,1);

    chunks{i} = t;
end

chunks = chunks(~cellfun(@isempty, chunks));
T = vertcat(chunks{:});
fprintf("loadBuda: %d slices, %d patients.\n", height(T), numel(unique(T.patient)));
end