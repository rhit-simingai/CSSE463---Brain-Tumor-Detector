function bw = brainMask(img, opts)
arguments
    img (:,:) double
    opts.MinFrac (1,1) double = 0.01
end

x = img - min(img(:));
if max(x(:)) > 0
    x = x / max(x(:));
end

t  = graythresh(x);
bw = x > max(t, eps);

if nnz(bw) < opts.MinFrac * numel(bw)
    bw = x > 0;
end

bw = imfill(bw, "holes");
bw = imclose(bw, strel("disk", 3));
if nnz(bw) > 0
    bw = bwareafilt(bw, 1);
end
bw = imfill(bw, "holes");
end
