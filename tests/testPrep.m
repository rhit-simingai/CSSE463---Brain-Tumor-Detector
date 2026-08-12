function tests = tPrep
tests = functiontests(localfunctions);
end

function testHarmonizeOutputSize(tc)
img = zeros(300, 180); img(100:200, 60:120) = 500;
out = bt.prep.harmonize(img, Size=224, Uint8=true);
tc.verifySize(out, [224 224]);
tc.verifyClass(out, "uint8");
end

function testAspectPreserved(tc)
img = zeros(400, 200); img(150:250, 50:150) = 800;
out = double(bt.prep.harmonize(img, Uint8=false));
bw  = out > (min(out(:)) + 1e-6);
[r, c] = find(bw);
ar = (max(r)-min(r)) / max(max(c)-min(c), 1);
tc.verifyLessThan(abs(ar - 1), 0.15, "aspect ratio not preserved");
end

function testMaskStatisticsNotBackgroundDriven(tc)
core = 400 + 40*randn(80);
a = zeros(200); a(60:139, 60:139) = core;
b = zeros(400); b(160:239, 160:239) = core;
oa = double(bt.prep.harmonize(a, Uint8=false));
ob = double(bt.prep.harmonize(b, Uint8=false));
tc.verifyLessThan(max(abs(oa(:) - ob(:))), 0.5, ...
    "background fraction is leaking into the normalisation");
end
