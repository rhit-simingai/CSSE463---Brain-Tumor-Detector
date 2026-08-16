function F = handcrafted(X, opts)
arguments
    X
    opts.Cells    (1,1) double = 8
    opts.OriBins  (1,1) double = 9
end

X = single(X);
if ndims(X) == 2
    X = reshape(X, size(X,1), size(X,2), 1);
end
[h, w, n] = size(X);

nc  = opts.Cells;
nb  = opts.OriBins;
ri  = min(floor((0:h-1) / (h/nc)), nc-1) + 1;
ci  = min(floor((0:w-1) / (w/nc)), nc-1) + 1;
cellId = repmat(ri(:), 1, w) + nc * (repmat(ci(:)', h, 1) - 1);
cellId = cellId(:);

nbrs = [-1 -1; -1 0; -1 1; 0 1; 1 1; 1 0; 1 -1; 0 -1];
pow2v = 2 .^ (0:7);

nHog = nc * nc * nb;
nLbp = 59;
nMom = 9;
F = zeros(n, nHog + nLbp + nMom, "single");

parfor k = 1:n
    I = X(:, :, k);

    [gx, gy] = imgradientxy(I, "sobel");
    mag = hypot(gx, gy);
    ang = atan2(gy, gx);
    ang(ang < 0) = ang(ang < 0) + pi;
    ob  = min(floor(ang / (pi/nb)), nb-1) + 1;

    lin = cellId + (nc*nc) * (ob(:) - 1);
    hog = accumarray(lin, double(mag(:)), [nHog 1]);
    hog = hog / (norm(hog) + 1e-6);

    C = I;
    code = zeros(h, w);
    for b = 1:8
        S = circshift(C, nbrs(b, :));
        code = code + pow2v(b) * double(S >= C);
    end
    code = code(2:end-1, 2:end-1);
    lbp  = bt.feat.uniformLbpHist(code);
    lbp  = lbp / (sum(lbp) + 1e-6);

    v = double(I(I > 0));
    if isempty(v), v = 0; end
    mom = [mean(v) std(v) skewness(v) kurtosis(v) ...
           prctile(v, [10 25 50 75 90])];
    mom(~isfinite(mom)) = 0;

    F(k, :) = single([hog(:)' lbp(:)' mom]);
end
end