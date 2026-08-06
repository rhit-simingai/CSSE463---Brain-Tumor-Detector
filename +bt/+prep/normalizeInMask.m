function out = normalizeInMask(img, bw, opts)
arguments
    img (:,:) double
    bw  (:,:) logical
    opts.LoPct (1,1) double = 1
    opts.HiPct (1,1) double = 99
end

v = img(bw);
if isempty(v)
    out = zeros(size(img)); return
end

lo = prctile(v, opts.LoPct);
hi = prctile(v, opts.HiPct);
if hi <= lo
    hi = lo + eps;
end

out = min(max(img, lo), hi);
v   = out(bw);
mu  = mean(v);
sd  = std(v);
if sd < eps, sd = 1; end
out = (out - mu) / sd;
out(~bw) = 0;
end
