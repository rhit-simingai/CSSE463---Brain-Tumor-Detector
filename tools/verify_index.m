function ok = verify_index(opts)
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

    T = readtable(p, TextType="string", VariableNamingRule="preserve");
    absPaths = T.relpath(contains(T.relpath, ":") | startsWith(T.relpath, "/"));
    if ~isempty(absPaths)
        fprintf(2, "[%s] ABSOLUTE PATH in manifest: %s\n", s, absPaths(1));
        ok = false;
    end %%this makes it possible for pathing to work on another machine; 
    %%without getting into it too much absolute paths break all portability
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

    if ismember("fold", string(T.Properties.VariableNames))
        [gi, uPat] = findgroups(string(T.patient));
        nf = splitapply(@(f) numel(unique(f)), T.fold, gi);
        leak = uPat(nf > 1);
        if isempty(leak)
            fprintf("[%s] fold invariant ok: no patient spans folds\n", s);
        else
            fprintf(2, "[%s] PATIENT LEAK: %d patient(s) span folds\n", ...
                s, numel(leak));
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
