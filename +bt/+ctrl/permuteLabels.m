function yPerm = permuteLabels(y, patient, seed)
arguments
    y       (:,1) categorical
    patient (:,1) string
    seed    (1,1) double = 0
end

rng(seed, "twister");

[gi, uPat] = findgroups(patient);
nPat = numel(uPat);

patLabel = categorical(strings(nPat, 1), categories(y));
for i = 1:nPat
    c = countcats(y(gi == i));
    [~, k] = max(c);
    cats = categories(y);
    patLabel(i) = categorical(cats(k), categories(y));
end

perm = randperm(nPat);
newPatLabel = patLabel(perm);

yPerm = newPatLabel(gi);
end