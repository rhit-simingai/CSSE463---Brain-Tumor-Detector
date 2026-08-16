function X4 = toFourD(X)
arguments
    X
end

if ndims(X) == 4
    X4 = X;
    return
end
if ndims(X) == 2
    X = reshape(X, size(X,1), size(X,2), 1);
end
[h, w, n] = size(X);
X4 = repmat(reshape(X, h, w, 1, n), 1, 1, 3, 1);
end