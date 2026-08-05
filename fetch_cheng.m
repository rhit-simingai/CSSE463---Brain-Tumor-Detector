function fetch_cheng(opts)
%FETCH_CHENG Download and verify the Cheng figshare dataset.
%
%   fetch_cheng
%   fetch_cheng(Dest="D:/data/brain/cheng", Unzip=true)
%
%   Enumerates the article's files through the figshare public API rather
%   than hard-coding ndownloader ids, which change between versions. Each
%   archive is checked against the repository's own supplied_md5 before
%   unzipping, so a truncated download immediately fails
%
%   The article is split into four ~200 MB zips because of a per-file size
%   limit on figshare, we need all four and should be able to do it in one
%   go
%
%   CC BY 4.0. Cite: Cheng J, et al. PLoS ONE 10(10): e0140381, 2015.
arguments
    opts.Dest    (1,1) string  = bt.io.dataRoot("cheng")
    opts.Article (1,1) string  = "1512427"
    opts.Unzip   (1,1) logical = true
end

dest = opts.Dest;
if ~isfolder(dest)
    mkdir(dest);
end

api = "https://api.figshare.com/v2/articles/" + opts.Article + "/files";
fprintf("Querying %s\n", api);
files = webread(api, weboptions(Timeout=60, ContentType="json"));

if isempty(files)
    error("bt:fetch:noFiles", "figshare returned no files for article %s.", ...
        opts.Article);
end

hashes = struct();

for i = 1:numel(files)
    f = files(i);
    if iscell(f), f = f{1}; end

    name = string(f.name);
    dst  = fullfile(dest, name);

    if isfile(dst)
        fprintf("[%d/%d] %s already present, verifying...\n", i, numel(files), name);
    else
        fprintf("[%d/%d] downloading %s (%.1f MB)...\n", ...
            i, numel(files), name, double(f.size)/1e6);
        websave(dst, string(f.download_url), weboptions(Timeout=1800));
    end

    got = bt.io.hashFile(dst, "MD5");
    if isfield(f, "supplied_md5") && ~isempty(f.supplied_md5)
        want = lower(string(f.supplied_md5));
        if got ~= want
            error("bt:fetch:checksumMismatch", ...
                "%s failed MD5. expected %s, got %s. Delete and retry.", ...
                name, want, got);
        end
        fprintf("    md5 ok\n");
    else
        warning("bt:fetch:noSuppliedHash", "No supplied_md5 for %s.", name);
    end

    key = matlab.lang.makeValidName(name);
    hashes.(key) = bt.io.hashFile(dst);

    if opts.Unzip && endsWith(name, ".zip")
        fprintf("    unzipping...\n");
        unzip(dst, dest);
    end
end

% ---- record provenance in index/sources.json ---------------------------
sp  = fullfile(bt.io.repoRoot(), "index", "sources.json");
src = jsondecode(fileread(sp));
src.cheng.retrieved      = string(datetime("now", Format="yyyy-MM-dd"));
src.cheng.archive_sha256 = hashes;
fid = fopen(sp, "w");
fprintf(fid, "%s", jsonencode(src, PrettyPrint=true));
fclose(fid);

n = numel(dir(fullfile(dest, "**", "*.mat")));
fprintf("\nDone. %d .mat files under %s\n", n, dest);
fprintf("Expected 3065 (3064 slices + cvind.mat).\n");
fprintf("Provenance written to index/sources.json -- commit it.\n");
end