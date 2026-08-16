function [out, bwOut, box] = cropToBrain(img, bw, opts)
arguments
    img (:,:) double
    bw  (:,:) logical
    opts.Margin (1,1) double = 4
end

if ~any(bw(:))
    out = img; bwOut = bw;
    box = [1 size(img,1) 1 size(img,2)];
    return
end

[r, c] = find(bw);
m  = opts.Margin;
r0 = max(min(r) - m, 1);   r1 = min(max(r) + m, size(img,1));
c0 = max(min(c) - m, 1);   c1 = min(max(c) + m, size(img,2));

out   = img(r0:r1, c0:c1);
bwOut = bw(r0:r1, c0:c1);
box   = [r0 r1 c0 c1];
end