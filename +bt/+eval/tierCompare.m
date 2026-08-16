function T = tierCompare(runDirs, opts)
arguments
    runDirs (:,2) string
    opts.Seed    (1,1) double  = 1
    opts.Verbose (1,1) logical = true
end

n = size(runDirs, 1);
name = strings(n, 1);
y    = cell(n, 1);
pred = cell(n, 1);
pat  = cell(n, 1);
bal  = nan(n, 1);

for k = 1:n
    name(k) = runDirs(k, 1);
    p = fullfile(runDirs(k, 2), "results.mat");
    if ~isfile(p)
        error("bt:eval:noRun", "No results.mat in %s", runDirs(k,2));
    end
    S = load(p);
    R = S.results;

    yy = []; ss = []; pp = strings(0,1);
    si = min(opts.Seed, size(R.models, 2));
    for f = 1:size(R.models, 1)
        m = R.models{f, si};
        yy = [yy; m.yTest];
        ss = [ss; m.scores];
        pp = [pp; m.patientTest];
    end

    cn = R.models{1, si}.model.ClassNames;
    [~, ix] = max(ss, [], 2);
    cv = cn(:);

    y{k}    = categorical(string(yy), cn);
    pred{k} = categorical(cv(ix(:)), cn);
    pat{k}  = pp;

    M = bt.eval.metrics(yy, ss, cn);
    bal(k) = M.balancedAcc;
end

for k = 2:n
    if ~isequal(pat{1}, pat{k})
        error("bt:eval:differentTestSets", ...
            "%s and %s were evaluated on different slices; McNemar needs " + ...
            "the same test set in the same order.", name(1), name(k));
    end
end

rows = cell(n*(n-1)/2, 1);
r = 0;

for a = 1:n-1
    for b = a+1:n
        ca = y{a} == pred{a};
        cb = y{b} == pred{b};

        n01 = nnz(~ca &  cb);
        n10 = nnz( ca & ~cb);
        nd  = n01 + n10;

        if nd == 0
            pv = 1; stat = 0;
        elseif nd < 25
            pv = 2 * binocdf(min(n01, n10), nd, 0.5);
            pv = min(pv, 1);
            stat = NaN;
        else
            stat = (abs(n01 - n10) - 1)^2 / nd;
            pv = 1 - chi2cdf(stat, 1);
        end

        r = r + 1;
        rows{r} = table(name(a), name(b), bal(a), bal(b), bal(b) - bal(a), ...
            n10, n01, stat, pv, ...
            VariableNames = ["tierA" "tierB" "balA" "balB" "delta" ...
                             "onlyA" "onlyB" "chi2" "p"]);
    end
end

T = vertcat(rows{:});
T.pHolm = holm(T.p);

if opts.Verbose
    fprintf("\nMcNemar, paired on %d slices from %d patients\n", ...
        numel(y{1}), numel(unique(pat{1})));
    fprintf("onlyA = A correct and B wrong; onlyB = the reverse\n\n");
    disp(T)
    fprintf("pHolm is Holm-Bonferroni corrected across %d comparisons.\n", height(T));
    fprintf("Slices within a patient are not independent, so p is indicative.\n");
end
end

function q = holm(p)
[s, o] = sort(p(:));
m = numel(s);
adj = s .* (m - (1:m)' + 1);
adj = cummax(adj);
q = nan(size(p));
q(o) = min(adj, 1);
end