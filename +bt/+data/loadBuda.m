function T = loadBuda(opts)
arguments
    opts.Root    (1,1) string = bt.io.dataRoot("buda")
    opts.Channel (1,1) double {mustBeMember(opts.Channel, [1 2 3])} = 2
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
fprintf("loadBuda: reading %d patients (channel %d)...\n", ...
    numel(d), opts.Channel);

for i = 1:numel(d)
    pname = string(d(i).name);
    tifs  = dir(fullfile(root, pname, "*.tif"));
    tifs  = tifs(~contains({tifs.name}, "_mask"));
    if isempty(tifs), continue; end

    names = string({tifs.name}');
    num   = cellfun(@(c) str2double(c{1}), ...
                    regexp(names, "_(\d+)\.tif$", "tokens", "once"));
    [num, ord] = sort(num);
    names = names(ord);

    m = numel(names);
    tFrac = zeros(m, 1);
    bFrac = zeros(m, 1);
    bPix  = zeros(m, 1);

    for j = 1:m
        img = imread(fullfile(root, pname, names(j)));
        ch  = double(img(:, :, opts.Channel));

        mp = fullfile(root, pname, replace(names(j), ".tif", "_mask.tif"));
        if isfile(mp)
            tm = imread(mp) > 0;
        else
            tm = false(size(ch));
        end

        bm = bt.prep.brainMask(ch);
        bPix(j)  = nnz(bm);
        bFrac(j) = bPix(j) / numel(bm);
        tFrac(j) = nnz(tm & bm) / max(bPix(j), 1);
    end

    classStr = repmat("none", m, 1);
    classStr(tFrac > 0) = "glioma";

    site = regexp(pname, "^TCGA_([A-Z0-9]{2})_", "tokens", "once");
    if isempty(site)
        site = "unknown";
    else
        site = string(site{1});
    end

    t = table();
    t.source      = repmat(categorical("buda"), m, 1);
    t.relpath     = fullfile(pname, names);
    t.patient     = repmat("buda_" + pname, m, 1);
    t.institution = repmat(categorical(site), m, 1);
    t.key         = repmat(opts.Channel, m, 1);
    t.class       = categorical(classStr, bt.data.classNames());
    t.plane       = repmat(categorical("axial", bt.data.planeNames()), m, 1);
    t.sliceIdx    = num(:);
    t.nSlices     = repmat(double(m), m, 1);
    t.relPos      = (1:m)' / double(m);
    t.tumorFrac   = tFrac;
    t.brainFrac   = bFrac;
    t.brainPix    = bPix;
    t.rows        = repmat(256, m, 1);
    t.cols        = repmat(256, m, 1);
    t.sha256      = strings(m, 1);

    chunks{i} = t;

    if mod(i, 20) == 0
        fprintf("  %d / %d\n", i, numel(d));
    end
end

chunks = chunks(~cellfun(@isempty, chunks));
if isempty(chunks)
    error("bt:data:noSlices", "No usable slices found under %s", root);
end
T = vertcat(chunks{:});

nPos = nnz(T.class == "glioma");
fprintf("loadBuda: %d slices (%d abnormal, %d clean), %d patients, %d sites.\n", ...
    height(T), nPos, height(T) - nPos, ...
    numel(unique(T.patient)), numel(unique(T.institution)));
end