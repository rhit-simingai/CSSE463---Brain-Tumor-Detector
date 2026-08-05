function [out, meta] = harmonize(img, opts)
%HARMONIZE Single shared preprocessing path for every dataset.
%
%   [out, meta] = bt.prep.harmonize(img)
%   [out, meta] = bt.prep.harmonize(img, Size=224, Uint8=true)
%
%   THERE ARE NO PER-DATASET BRANCHES IN THIS FUNCTION.
%
%   Steps:
%     1. single channel double
%     2. brain mask
%     3. crop to mask bounding box + margin
%     4. aspect-preserving resize with zero pad (NEVER SQUASH)
%     5. percentile clip on in-mask pixels
%     6. z-score on in-mask pixels
%     7. optional uint8 for the on-disk cache
%
%   Uint8 packing: clip at +/-ClipSigma and map linearly to 0..255. The
%   affine is fixed and documented so the cache is reversible and two
%   machines can be checked for byte equality.
%
%   Note the input size differs by backbone: AlexNet is 227, ResNet-18 is
%   224. Pin it in config, do NOT hardcode anywhere later

arguments
    img (:,:,:) double
    opts.Size      (1,1) double  = 224
    opts.Margin    (1,1) double  = 4
    opts.LoPct     (1,1) double  = 1
    opts.HiPct     (1,1) double  = 99
    opts.ClipSigma (1,1) double  = 3
    opts.Uint8     (1,1) logical = true
end

% ---- 1. single channel --------------------------------------------------
if size(img, 3) > 1
    img = double(img(:, :, min(2, size(img,3))));   % FLAIR-ish middle channel
else
    img = double(img);
end

% ---- 2-3. mask and crop -------------------------------------------------
bw = bt.prep.brainMask(img);
[img, bw] = bt.prep.cropToBrain(img, bw, Margin=opts.Margin);

% ---- 4. aspect-preserving resize + pad ---------------------------------
S = opts.Size;
[h, w] = size(img);
s = S / max(h, w);
img = imresize(img, [max(round(h*s),1) max(round(w*s),1)], "bilinear");
bw  = imresize(bw,  [max(round(h*s),1) max(round(w*s),1)], "nearest");

[h2, w2] = size(img);
padT = floor((S - h2) / 2);  padB = S - h2 - padT;
padL = floor((S - w2) / 2);  padR = S - w2 - padL;
img = padarray(img, [padT padL], 0, "pre");
img = padarray(img, [padB padR], 0, "post");
bw  = padarray(bw,  [padT padL], false, "pre");
bw  = padarray(bw,  [padB padR], false, "post");

% ---- 5-6. clip and z-score, in-mask statistics -------------------------
out = bt.prep.normalizeInMask(img, bw, LoPct=opts.LoPct, HiPct=opts.HiPct);

meta = struct( ...
    "size",      S, ...
    "clipSigma", opts.ClipSigma, ...
    "brainFrac", nnz(bw) / numel(bw), ...
    "packed",    opts.Uint8);

% ---- 7. optional uint8 cache packing ------------------------------------
if opts.Uint8
    c   = opts.ClipSigma;
    out = min(max(out, -c), c);
    out = uint8(round((out + c) / (2*c) * 255));
    meta.unpack = sprintf("double(x)/255*%g - %g", 2*c, c);
end
end