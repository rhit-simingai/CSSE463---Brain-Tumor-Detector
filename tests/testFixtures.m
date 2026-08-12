function tests = tFixtures
tests = functiontests(localfunctions);
end

function testChengLoader(tc)
fx = fullfile(bt.io.repoRoot(), "tests", "fixtures", "cheng");
tc.assumeTrue(isfolder(fx), "fixtures not generated");
T = bt.data.loadCheng(Root=fx);
tc.verifyGreaterThan(height(T), 0);
tc.verifyTrue(all(startsWith(T.patient, "cheng_")));
end

function testBudaLoader(tc)
fx = fullfile(bt.io.repoRoot(), "tests", "fixtures", "buda");
tc.assumeTrue(isfolder(fx), "fixtures not generated");
T = bt.data.loadBuda(Root=fx);
tc.verifyGreaterThan(height(T), 0);
tc.verifyTrue(all(startsWith(T.patient, "buda_")));

sites = string(T.institution);
tc.verifyGreaterThan(numel(unique(sites)), 1);
tc.verifyTrue(all(strlength(sites) == 2));

tc.verifyTrue(any(T.class == "glioma"));
tc.verifyTrue(any(T.class == "none"));
tc.verifyTrue(all(T.relPos > 0 & T.relPos <= 1));
end

function testBudaChannelSelection(tc)
fx = fullfile(bt.io.repoRoot(), "tests", "fixtures", "buda");
tc.assumeTrue(isfolder(fx), "fixtures not generated");

d = dir(fullfile(fx, "TCGA_*")); d = d([d.isdir]);
tifs = dir(fullfile(fx, d(1).name, "*_mask.tif"));
lesion = "";
for k = 1:numel(tifs)
    if any(imread(fullfile(tifs(k).folder, tifs(k).name)) > 0, "all")
        lesion = string(replace(tifs(k).name, "_mask", "")); break
    end
end
tc.assumeNotEmpty(char(lesion), "no lesion-bearing fixture slice");

img = imread(fullfile(fx, d(1).name, lesion));
m   = imread(fullfile(fx, d(1).name, replace(lesion, ".tif", "_mask.tif"))) > 0;
c2 = double(img(:,:,2)); c3 = double(img(:,:,3));
tc.verifyGreaterThan(mean(c2(m)) - mean(c2(~m & c2>0)), ...
                     mean(c3(m)) - mean(c3(~m & c3>0)));
end

function testBraTSLoaderStillWorks(tc)
fx = fullfile(bt.io.repoRoot(), "tests", "fixtures", "brats");
tc.assumeTrue(isfolder(fx), "fixtures not generated");
B = bt.data.loadBraTS(Root=fx, MaxCases=3);
tc.verifyGreaterThan(height(B), 0);
tc.verifyFalse(any(contains(B.patient, "-000")));
end
