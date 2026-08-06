function img = readSlice(path, key)
arguments
    path (1,1) string
    key  (1,1) double = NaN
end

[~, ~, ext] = fileparts(path);
switch lower(string(ext))
    case ".mat"
        S = load(path);
        img = double(S.cjdata.image);
    case ".gz"
        v = niftiread(path);
        img = double(v(:, :, key));
    case {".tif" ".tiff" ".png"}
        img = double(imread(path));
    otherwise
        error("bt:data:unknownFormat", "No reader for '%s'.", ext);
end
end
