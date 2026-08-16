function Xout = maskOutBrain(X, opts)
arguments
    X
    opts.Invert (1,1) logical = false
end

if ndims(X) == 2
    X = reshape(X, size(X,1), size(X,2), 1);
end

Xout = X;
n = size(X, 3);

for k = 1:n
    I  = X(:, :, k);
    bg = (I == 0);
    if opts.Invert
        I(bg) = 0;
    else
        I(~bg) = 0;
    end
    Xout(:, :, k) = I;
end
end