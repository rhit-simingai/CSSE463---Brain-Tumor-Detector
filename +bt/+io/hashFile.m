function hex = hashFile(path, algo)
arguments
    path (1,1) string
    algo (1,1) string = "SHA-256"
end

if ~isfile(path)
    error("bt:io:noSuchFile", "File not found: %s", path);
end

md  = java.security.MessageDigest.getInstance(algo);
fid = fopen(path, "r");
c   = onCleanup(@() fclose(fid));

chunk = 2^22;
while true
    b = fread(fid, chunk, "*uint8");
    if isempty(b), break; end
    md.update(typecast(b, "int8"));
end

d   = typecast(md.digest(), "uint8");
hex = string(lower(reshape(dec2hex(d, 2)', 1, [])));
end
