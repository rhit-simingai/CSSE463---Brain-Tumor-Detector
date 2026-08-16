function tests = testSplit
tests = functiontests(localfunctions);
end

function [T, X, cp] = makeFake(nPat, nSl)
rng(0, "twister");
rows = cell(nPat, 1);
for i = 1:nPat
    z = (1:nSl)';
    tf = zeros(nSl, 1);
    lo  = 0.20 + 0.35 * mod(i, 5) / 5;
    mid = z > lo*nSl & z < (lo + 0.25)*nSl;
    tf(mid) = 0.05;
    t = table();
    t.source    = repmat(categorical("buda"), nSl, 1);
    t.relpath   = repmat("f.tif", nSl, 1);
    t.patient   = repmat("p" + string(i), nSl, 1);
    t.class     = categorical(repmat("none", nSl, 1), bt.data.classNames());
    t.class(mid)= categorical("glioma", bt.data.classNames());
    t.plane     = repmat(categorical("axial", bt.data.planeNames()), nSl, 1);
    t.sliceIdx  = z;
    t.nSlices   = repmat(nSl, nSl, 1);
    t.relPos    = z / nSl;
    t.tumorFrac = tf;
    t.brainFrac = repmat(0.3, nSl, 1);
    t.brainPix  = repmat(20000, nSl, 1);
    t.brainPix(1) = 500;
    t.brainPix(end) = 800;
    t.fold      = repmat(mod(i-1, 5) + 1, nSl, 1);
    rows{i} = t;
end
T = vertcat(rows{:});
T.row = (1:height(T))';
X = uint8(randi([1 255], 224, 224, height(T)));
cp = fullfile(tempdir, "bt_test_cache.mat");
save(cp, "X", "-v7.3");
end

function testNoPatientAcrossRoles(tc)
[T, ~, cp] = makeFake(20, 30);
[~, ~, ptr] = bt.data.assembleSplit("buda", 3, "train", ...
    Manifest=T, CachePath=cp);
[~, ~, pte] = bt.data.assembleSplit("buda", 3, "test", ...
    Manifest=T, CachePath=cp);
[~, ~, pva] = bt.data.assembleSplit("buda", 3, "val", ...
    Manifest=T, CachePath=cp);
tc.verifyEmpty(intersect(ptr, pte));
tc.verifyEmpty(intersect(ptr, pva));
tc.verifyEmpty(intersect(pva, pte));
end

function testQualityFilterDropsDegenerate(tc)
[T, ~, cp] = makeFake(20, 30);
[~, ~, ~, i1] = bt.data.assembleSplit("buda", 1, "all", ...
    Manifest=T, CachePath=cp, Quality=true);
[~, ~, ~, i0] = bt.data.assembleSplit("buda", 1, "all", ...
    Manifest=T, CachePath=cp, Quality=false);
tc.verifyEqual(i0.nSelected - i1.nSelected, 40);
tc.verifyEqual(i1.quality.degenerate, 40);
end

function testBinarize(tc)
[T, ~, cp] = makeFake(20, 30);
[~, y] = bt.data.assembleSplit("buda", 1, "all", ...
    Manifest=T, CachePath=cp, Binarize=true);
tc.verifyEqual(sort(string(categories(y))), ["none"; "tumor"]);
end

function testMatchingBalancesPosition(tc)
[T, ~, cp] = makeFake(20, 30);
cfg = bt.io.defaultConfig();
[~, ym, pm, im] = bt.data.assembleSplit("buda", 1, "train", ...
    Manifest=T, CachePath=cp, Binarize=true, MatchSlices=true);

r = nnz(ym == "tumor") / numel(ym);
tc.verifyLessThan(abs(r - 0.5), 0.02);
tc.verifyTrue(im.matched);
tc.verifyGreaterThan(numel(unique(pm)), 5);

Tm    = T(im.rows, :);
edges = linspace(0, 1, cfg.matchBins + 1);
hp    = histcounts(Tm.relPos(Tm.tumorFrac > 0),  edges);
hn    = histcounts(Tm.relPos(Tm.tumorFrac == 0), edges);
tc.verifyEqual(hp, hn);
end

function testCacheAlignment(tc)
[T, X, cp] = makeFake(20, 30);
[Xs, ~, ~, info] = bt.data.assembleSplit("buda", 2, "test", ...
    Manifest=T, CachePath=cp);
tc.verifyEqual(size(Xs, 3), info.nSelected);
tc.verifyEqual(Xs(:, :, 1), X(:, :, info.rows(1)));
tc.verifyEqual(Xs(:, :, end), X(:, :, info.rows(end)));
end

function testMajorityModelBeatsNothing(tc)
[T, ~, cp] = makeFake(20, 30);
[Xtr, ytr] = bt.data.assembleSplit("buda", 1, "train", ...
    Manifest=T, CachePath=cp, Binarize=true);
[Xte, yte] = bt.data.assembleSplit("buda", 1, "test", ...
    Manifest=T, CachePath=cp, Binarize=true);
m = bt.models.MajorityModel();
m = fit(m, Xtr, ytr);
sc = predict(m, Xte);
tc.verifySize(sc, [numel(yte) 2]);
tc.verifyEqual(sum(sc(1, :)), 1, "AbsTol", 1e-10);
M = bt.eval.metrics(yte, sc, m.ClassNames);
tc.verifyGreaterThanOrEqual(M.accuracy, 0.5);
end

function testMetricsBinaryFields(tc)
y  = categorical(["none" "none" "tumor" "tumor"]', ["none" "tumor"]);
sc = [0.9 0.1; 0.8 0.2; 0.3 0.7; 0.2 0.8];
M  = bt.eval.metrics(y, sc, ["none" "tumor"]);
tc.verifyEqual(M.accuracy, 1);
tc.verifyEqual(M.auc, 1);
tc.verifyTrue(isfield(M, "sensAtSpec"));
tc.verifyEqual(size(M.confusion), [2 2]);
end

function testHandcraftedShape(tc)
X = uint8(randi([1 255], 224, 224, 5));
F = bt.feat.handcrafted(X);
tc.verifyEqual(size(F, 1), 5);
tc.verifyTrue(all(isfinite(F), "all"));
end