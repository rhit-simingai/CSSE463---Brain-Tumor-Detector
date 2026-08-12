function bw = brainMask(img, opts)
arguments
    img (:,:) double
    opts.MinFrac     (1,1) double = 0.01
    opts.ErodeRadius (1,1) double = 8
    opts.MinPixels   (1,1) double = 3000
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

ws = warning("off", "images:bwfilt:tie");
if nnz(bw) > 0
    bw = bwareafilt(bw, 1);
end

r  = opts.ErodeRadius;
er = imerode(bw, strel("disk", r));
if nnz(er) > opts.MinPixels
    er = bwareafilt(er, 1);
    bw = imdilate(er, strel("disk", r)) & bw;
    if nnz(bw) > 0
        bw = bwareafilt(bw, 1);
    end
end
warning(ws);

bw = imfill(bw, "holes");
end