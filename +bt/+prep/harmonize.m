function [out, meta] = harmonize(img, opts)
arguments
    img (:,:,:) double
    opts.Size      (1,1) double  = 224
    opts.Channel   (1,1) double  = 2
    opts.Margin    (1,1) double  = 4
    opts.LoPct     (1,1) double  = 1
    opts.HiPct     (1,1) double  = 99
    opts.ClipSigma (1,1) double  = 3
    opts.Uint8     (1,1) logical = true
end

if size(img, 3) > 1
    c   = min(opts.Channel, size(img, 3));
    img = double(img(:, :, c));
else
    img = double(img);
end

bw = bt.prep.brainMask(img);
[img, bw] = bt.prep.cropToBrain(img, bw, Margin=opts.Margin);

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

out = bt.prep.normalizeInMask(img, bw, LoPct=opts.LoPct, HiPct=opts.HiPct);

meta = struct( ...
    "size",      S, ...
    "clipSigma", opts.ClipSigma, ...
    "brainFrac", nnz(bw) / numel(bw), ...
    "packed",    opts.Uint8);

if opts.Uint8
    c   = opts.ClipSigma;
    out = min(max(out, -c), c);
    out = uint8(1 + round((out + c) / (2*c) * 254));
    out(~bw) = 0;
    meta.unpack = sprintf("(double(x)-1)/254*%g - %g, 0 = background", 2*c, c);
end
end
