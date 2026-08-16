function [T, panel] = gradcamPanel(net, X, y, rows, opts)
arguments
    net
    X
    y     (:,1) categorical
    rows  (:,1) double
    opts.ClassNames   (1,:) string = string(categories(y))'
    opts.FeatureLayer (1,1) string = "res5b_relu"
    opts.Source       (1,1) string = "cheng"
    opts.Channel      (1,1) double = 2
    opts.Size         (1,1) double = 224
    opts.Mode         (1,1) string {mustBeMember(opts.Mode, ["areaMatched" "percentile"])} = "areaMatched"
    opts.Percentile   (1,1) double = 80
    opts.MaxSlices    (1,1) double = Inf
    opts.OutDir       (1,1) string = ""
    opts.Verbose      (1,1) logical = true
end

cn = opts.ClassNames;

names = string({net.Layers.Name});
if ~any(names == opts.FeatureLayer)
    nn   = numel(names);
    tail = names(max(1, nn-6) : nn);
    error("bt:eval:noFeatureLayer", ...
        "Layer %s is not in the network. Final layers: %s", ...
        opts.FeatureLayer, strjoin(tail, ", "));
end

n = min(numel(rows), opts.MaxSlices);
if n < numel(rows)
    sel = round(linspace(1, numel(rows), n));
else
    sel = 1:numel(rows);
end

Tm = bt.data.loadManifest(opts.Source);
paths = bt.io.resolve(Tm(rows(sel), :));

scores = predictScores(net, X(:, :, sel));
[conf, ki] = max(scores, [], 2);
pred  = categorical(cn(ki(:))', cn);
truth = categorical(string(y(sel)), cn);
correct = pred == truth;

iou = nan(n,1); pointing = nan(n,1); massIn = nan(n,1);
maskFrac = nan(n,1); iouChance = nan(n,1); pointChance = nan(n,1);
valid = false(n,1);
cams  = zeros(opts.Size, opts.Size, n, "single");
masks = false(opts.Size, opts.Size, n);

if opts.Verbose
    fprintf("gradcamPanel: %d slices, feature layer %s, mode %s\n", ...
        n, opts.FeatureLayer, opts.Mode);
end

for i = 1:n
    img = bt.data.readSlice(paths(i), NaN);
    tm  = tumorMaskOf(paths(i), size(img,1), size(img,2));
    if isempty(tm)
        continue
    end

    m = bt.prep.harmonizeMask(img, tm, Size=opts.Size, Channel=opts.Channel);
    masks(:, :, i) = m;

    x4  = single(bt.models.toFourD(X(:, :, sel(i))));
    dlX = dlarray(x4, "SSCB");
    k   = ki(i);

    try
        cam = gradCAM(net, dlX, @(Y) Y(k), ...
                FeatureLayer     = opts.FeatureLayer, ...
                OutputUpsampling = "bicubic");
    catch ME
        if opts.Verbose && i == 1
            fprintf(2, "gradCAM failed: %s\n", ME.message);
        end
        continue
    end

    if isa(cam, "dlarray")
        cam = extractdata(cam);
    end
    cam = double(squeeze(cam));

    if ~isequal(size(cam), [opts.Size opts.Size])
        error("bt:eval:camSize", ...
            "gradCAM returned %s, expected %dx%d.", ...
            mat2str(size(cam)), opts.Size, opts.Size);
    end
    cams(:, :, i) = single(cam);

    reg = X(:, :, sel(i)) > 0;
    Mi  = bt.eval.camMetrics(cam, m, Region=reg, ...
              Mode=opts.Mode, Percentile=opts.Percentile);

    iou(i)         = Mi.iou;
    pointing(i)    = Mi.pointing;
    massIn(i)      = Mi.massIn;
    maskFrac(i)    = Mi.maskFrac;
    iouChance(i)   = Mi.iouChance;
    pointChance(i) = Mi.pointingChance;
    valid(i)       = Mi.valid;

    if opts.Verbose && mod(i, 50) == 0
        fprintf("  %d / %d\n", i, n);
    end
end

T = table(rows(sel), truth, pred, correct, conf, ...
          iou, pointing, massIn, maskFrac, iouChance, pointChance, valid, ...
    VariableNames = ["row" "truth" "pred" "correct" "confidence" ...
                     "iou" "pointing" "massIn" "maskFrac" ...
                     "iouChance" "pointingChance" "valid"]);

v = T(T.valid, :);
if isempty(v)
    warning("bt:eval:noValidCam", "No slices produced a usable CAM.");
    panel = [];
    return
end

if opts.Verbose
    mIoU = mean(v.iou);
    cIoU = mean(v.iouChance);
    mPt  = mean(v.pointing);
    cPt  = mean(v.pointingChance);

    fprintf("\nCAM localisation, %d valid slices, %s selection\n", ...
        height(v), opts.Mode);
    fprintf("  mask fraction of brain   %.4f\n", mean(v.maskFrac));
    fprintf("  IoU            %.4f   chance %.4f   ratio %.2f\n", ...
        mIoU, cIoU, mIoU / max(cIoU, eps));
    fprintf("  pointing       %.4f   chance %.4f   ratio %.2f\n", ...
        mPt, cPt, mPt / max(cPt, eps));
    fprintf("  mass in mask   %.4f   chance %.4f   ratio %.2f\n", ...
        mean(v.massIn), mean(v.maskFrac), ...
        mean(v.massIn) / max(mean(v.maskFrac), eps));

    if height(v) > 5
        [~, pIoU] = ttest(v.iou - v.iouChance, 0, "Tail", "right");
        [~, pPt]  = ttest(v.pointing - v.pointingChance, 0, "Tail", "right");
        fprintf("  above chance   IoU p=%.2g   pointing p=%.2g\n", pIoU, pPt);
        fprintf("  (slices within a patient are not independent; indicative only)\n");
    end

    fprintf("\nby predicted class\n");
    fprintf("  %-11s %5s %8s %8s %7s %9s %7s\n", ...
        "class", "n", "IoU", "chance", "ratio", "pointing", "ratio");
    for c = cn
        s = v.pred == c;
        if ~any(s), continue; end
        fprintf("  %-11s %5d %8.4f %8.4f %7.2f %9.4f %7.2f\n", ...
            c, nnz(s), mean(v.iou(s)), mean(v.iouChance(s)), ...
            mean(v.iou(s)) / max(mean(v.iouChance(s)), eps), ...
            mean(v.pointing(s)), ...
            mean(v.pointing(s)) / max(mean(v.pointingChance(s)), eps));
    end

    fprintf("\nby prediction outcome\n");
    for b = [true false]
        s = v.correct == b;
        if ~any(s), continue; end
        lbl = "correct";
        if ~b, lbl = "incorrect"; end
        fprintf("  %-9s n=%4d  IoU %.4f (ratio %.2f)  pointing %.4f\n", ...
            lbl, nnz(s), mean(v.iou(s)), ...
            mean(v.iou(s)) / max(mean(v.iouChance(s)), eps), ...
            mean(v.pointing(s)));
    end
end

panel = buildPanel(X(:, :, sel), cams, masks, T, opts);
end

function s = predictScores(net, X)
X4 = single(bt.models.toFourD(X));
s  = double(minibatchpredict(net, X4, ...
        MiniBatchSize = 32, InputDataFormats = "SSCB"));
if size(s, 1) ~= size(X, 3)
    s = s';
end
end

function tm = tumorMaskOf(p, h, w)
tm = [];
[~, ~, ext] = fileparts(p);
if lower(string(ext)) ~= ".mat"
    return
end
S = load(p);
if ~isfield(S, "cjdata"), return; end
cj = S.cjdata;
if isfield(cj, "tumorMask") && ~isempty(cj.tumorMask)
    tm = logical(cj.tumorMask);
elseif isfield(cj, "tumorBorder") && ~isempty(cj.tumorBorder)
    b  = double(cj.tumorBorder(:));
    yx = reshape(b, 2, []);
    tm = poly2mask(yx(2,:), yx(1,:), h, w);
end
end

function fig = buildPanel(X, cams, masks, T, opts)
v = find(T.valid);
if isempty(v), fig = []; return; end

hiOk  = pickBy(T, v,  T.correct & T.valid, "confidence", "descend", 3);
medOk = pickMedian(T, v, T.correct & T.valid, 3);
hiBad = pickBy(T, v, ~T.correct & T.valid, "confidence", "descend", 3);
loBad = pickBy(T, v, ~T.correct & T.valid, "iou",        "ascend",  3);

idx  = [hiOk; medOk; hiBad; loBad];
tags = [repmat("correct, most confident", numel(hiOk), 1); ...
        repmat("correct, median IoU",     numel(medOk), 1); ...
        repmat("WRONG, most confident",   numel(hiBad), 1); ...
        repmat("WRONG, worst IoU",        numel(loBad), 1)];

ss = get(0, "ScreenSize");
fw = min(900, ss(3) - 100);
fh = min(950, ss(4) - 120);
fig = figure("Name", "gradCAM panel", "Color", "w", ...
             "Units", "pixels", ...
             "Position", [50 60 fw fh], ...
             "MenuBar", "figure", "WindowStyle", "normal");
movegui(fig, "center");
tl = tiledlayout(fig, 4, 3, TileSpacing="compact", Padding="compact");

for j = 1:numel(idx)
    i = idx(j);
    nexttile(tl);
    imshow(mat2gray(double(X(:, :, i)))); hold on

    reg = double(X(:, :, i)) > 0;
    c = double(cams(:, :, i));
    c(~reg) = 0;
    c = c - min(c(reg));
    c(~reg) = 0;
    if max(c(:)) > 0, c = c / max(c(:)); end

    hIm = imagesc(c);
    set(hIm, "AlphaData", 0.6 * (c .^ 2) .* reg);
    colormap(gca, "hot");

    if any(masks(:, :, i), "all")
        visboundaries(masks(:, :, i), Color="c", LineWidth=1.0);
    end

    title(sprintf("%s\n%s to %s   IoU %.3f (x%.1f)", tags(j), ...
        string(T.truth(i)), string(T.pred(i)), T.iou(i), ...
        T.iou(i) / max(T.iouChance(i), eps)), ...
        FontSize=8, Interpreter="none");
    hold off
end

title(tl, "Grad-CAM: cyan outline is the annotated tumour");

if opts.OutDir ~= ""
    if ~isfolder(opts.OutDir), mkdir(opts.OutDir); end
    exportgraphics(fig, fullfile(opts.OutDir, "gradcam_panel.png"), ...
        Resolution=200);
end
end

function out = pickBy(T, v, mask, col, dir, k)
cand = v(mask(v));
if isempty(cand), out = []; return; end
[~, o] = sort(T.(col)(cand), dir);
out = cand(o(1:min(k, numel(o))));
end

function out = pickMedian(T, v, mask, k)
cand = v(mask(v));
if isempty(cand), out = []; return; end
[~, o] = sort(T.iou(cand), "ascend");
mid = round(numel(o)/2);
lo  = max(1, mid - floor(k/2));
hi  = min(numel(o), lo + k - 1);
out = cand(o(lo:hi));
end