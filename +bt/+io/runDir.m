function d = runDir(tag)
arguments
    tag (1,1) string
end

stamp = string(datetime("now", "Format", "yyyyMMdd_HHmmss"));
d     = fullfile(bt.io.dataRoot("runs"), stamp + "_" + tag);

if ~isfolder(d)
    mkdir(d);
end
mkdir(fullfile(d, "figures"));
end
