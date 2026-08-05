function ok = verify_index(opts)
%VERIFY_INDEX Check that local data matches the committed manifests.
%   ok = verify_index()
%   ok = verify_index(Sources="cheng", Full=true)
%   Fast mode checks that every file referenced by the manifest exists.
%   Full mode also rehashes files that carry a sha256 in the manifest,
%   which catches 1. partial downloads and 2. corruption.
% We can use this to check if each team member has correct data

arguments
    opts.Sources (1,:) string  = ["cheng" "brats"]
    opts.Full    (1,1) logical = false
end

ok = true;
idxDir = fullfile(bt.io.repoRoot(), "index");

for s = opts.Sources
    p = fullfile(idxDir, "manifest_" + s + ".csv");
    if ~isfile(p)
        fprintf(2, "[%s] no manifest at %s -- run s01_build_manifest\n", s, p);
        ok = false; continue
    end

    T = readtable(p, TextType="string");
    paths = bt.io.resolve(T);
    uniqPaths = unique(paths);

    missing = uniqPaths(~isfile(uniqPaths));
    if isempty(missing)
        fprintf("[%s] %d rows, %d files, all present\n", ...
            s, height(T), numel(uniqPaths));
    else
        fprintf(2, "[%s] %d of %d files MISSING, first: %s\n", ...
            s, numel(missing), numel(uniqPaths), missing(1));
        ok = false;
    end

    if opts.Full && ismember("sha256", string(T.Properties.VariableNames))
        has = find(strlength(T.sha256) > 0);
        bad = 0;
        for i = has'
            if ~isfile(paths(i)), continue; end
            if bt.io.hashFile(paths(i)) ~= T.sha256(i)
                fprintf(2, "[%s] hash mismatch: %s\n", s, T.relpath(i));
                bad = bad + 1; ok = false;
            end
        end
        fprintf("[%s] hashed %d files, %d mismatches\n", s, numel(has), bad);
    end

    % fold invariant
    if ismember("fold", string(T.Properties.VariableNames))
        g = groupsummary(T, "patient", "nunique", "fold");
        leak = g(g.nunique_fold > 1, :);
        if isempty(leak)
            fprintf("[%s] fold invariant ok: no patient spans folds\n", s);
        else
            fprintf(2, "[%s] PATIENT LEAK: %d patient(s) span folds\n", ...
                s, height(leak));
            ok = false;
        end
    end
end

if ok
    fprintf("\nverify_index: PASS\n");
else
    fprintf(2, "\nverify_index: FAIL\n");
end
end