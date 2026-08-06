clear; clc;
setup;
cfg = bt.io.defaultConfig();

SOURCES = ["cheng" "buda"];
SZ      = 224;

cacheRoot = bt.io.dataRoot("cache");
if ~isfolder(cacheRoot), mkdir(cacheRoot); end
for s = SOURCES
    T = readtable(fullfile(bt.io.repoRoot(), "index", "manifest_" + s + ".csv"), ...
                  TextType="string");
    paths = bt.io.resolve(T);
    n = height(T);
    X = zeros(SZ, SZ, n, "uint8");

    fprintf("caching %s: %d slices\n", s, n);
    tic;
    for i = 1:n
        img = bt.data.readSlice(paths(i), T.key(i));
        X(:,:,i) = bt.prep.harmonize(img, Size=SZ, Uint8=true, ...
                                     Channel=cfg.budaChannel);
        if mod(i, 500) == 0
            fprintf("  %d / %d  (%.0f s)\n", i, n, toc);
        end
    end

    out = fullfile(cacheRoot, sprintf("cache_%s_%d.mat", s, SZ));
    save(out, "X", "-v7.3");
    fprintf("wrote %s (%.0f MB), sha256 %s\n", out, ...
        dir(out).bytes/1e6, bt.io.hashFile(out));
end

fprintf("\nRecord the cache hashes in your run log. Two machines with the\n");
fprintf("same manifest and the same harmonize should produce the same hash.\n");
