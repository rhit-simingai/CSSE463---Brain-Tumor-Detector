function tests = tPartition
tests = functiontests(localfunctions);
end

function testNoPatientSpansFolds(tc)
p = repelem(string(1:20)', 8, 1);
c = categorical(repmat("glioma", numel(p), 1), bt.data.classNames());
f = bt.data.groupedPartition(p, c, K=5, Seed=0);
for u = unique(p)'
    tc.verifyEqual(numel(unique(f(p == u))), 1, ...
        "patient " + u + " spans folds");
end
end

function testDeterministic(tc)
p = repelem(string(1:20)', 8, 1);
c = categorical(repmat("glioma", numel(p), 1), bt.data.classNames());
tc.verifyEqual(bt.data.groupedPartition(p, c, Seed=7), ...
               bt.data.groupedPartition(p, c, Seed=7));
end

function testRejectsTooFewPatients(tc)
p = repelem(string(1:3)', 4, 1);
c = categorical(repmat("glioma", numel(p), 1), bt.data.classNames());
tc.verifyError(@() bt.data.groupedPartition(p, c, K=5), ...
               "bt:data:tooFewPatients");
end
