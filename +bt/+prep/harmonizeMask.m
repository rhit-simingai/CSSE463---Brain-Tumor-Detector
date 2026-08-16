function [mOut, box] = harmonizeMask(img, mask, opts)
arguments
    img  (:,:,:) double
    mask (:,:) logical
    opts.Size    (1,1) double = 224
    opts.Channel (1,1) double = 2
    opts.Margin  (1,1) double = 4
end

if size(img, 3) > 1
    c   = min(opts.Channel, size(img, 3));
    img = double(img(:, :, c));
else
    img = double(img);
end

if ~isequal(size(mask), size(img))
    error("bt:prep:maskSizeMismatch", ...
        "mask is %dx%d but image is %dx%d.", ...
        size(mask,1), size(mask,2), size(img,1), size(img,2));
end

bw = bt.prep.brainMask(img);
[img, ~, box] = bt.prep.cropToBrain(img, bw, Margin=opts.Margin);
mask = mask(box(1):box(2), box(3):box(4));

S = opts.Size;
[h, w] = size(img);
s = S / max(h, w);
th = max(round(h*s), 1);
tw = max(round(w*s), 1);
mask = imresize(mask, [th tw], "nearest");

padT = floor((S - th) / 2);  padB = S - th - padT;
padL = floor((S - tw) / 2);  padR = S - tw - padL;
mask = padarray(mask, [padT padL], false, "pre");
mOut = padarray(mask, [padB padR], false, "post");
end