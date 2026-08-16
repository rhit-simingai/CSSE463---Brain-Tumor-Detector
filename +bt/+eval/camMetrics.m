function M = camMetrics(cam, mask, opts)
arguments
    cam  (:,:) double
    mask (:,:) logical
    opts.Region     (:,:) logical = true(size(cam))
    opts.Mode       (1,1) string {mustBeMember(opts.Mode, ["areaMatched" "percentile"])} = "areaMatched"
    opts.Percentile (1,1) double = 80
end

if ~isequal(size(cam), size(mask))
    error("bt:eval:camSizeMismatch", "cam %s, mask %s.", ...
        mat2str(size(cam)), mat2str(size(mask)));
end

reg = opts.Region;
if ~isequal(size(reg), size(cam))
    reg = true(size(cam));
end

M = struct("iou", NaN, "pointing", NaN, "massIn", NaN, ...
           "maskFrac", nnz(mask) / max(nnz(reg), 1), ...
           "iouChance", NaN, "pointingChance", NaN, ...
           "nMask", nnz(mask), "valid", false);

if ~any(mask(:)) || ~any(reg(:))
    return
end

c = cam;
c(~isfinite(c)) = 0;
v = c(reg);
lo = min(v);
c = c - lo;
v = v - lo;
hi = max(v);
if hi <= 0
    return
end
c = c / hi;
c(~reg) = 0;
v = c(reg);

if opts.Mode == "areaMatched"
    k = min(nnz(mask), numel(v));
    s = sort(v, "descend");
    thr = s(k);
else
    thr = prctile(v, opts.Percentile);
end

bin = (c >= thr) & reg;

M.iou = nnz(bin & mask) / max(nnz(bin | mask), 1);

[~, ix] = max(c(:));
M.pointing = double(mask(ix));

M.massIn = sum(c(mask & reg)) / max(sum(c(reg)), eps);
M.nSelected = nnz(bin);
f = nnz(mask) / nnz(reg);
M.iouChance      = f / (2 - f);
M.pointingChance = f;
M.valid = true;
end