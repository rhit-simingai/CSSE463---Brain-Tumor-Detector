function hst = uniformLbpHist(code)
arguments
    code double
end

persistent lut
if isempty(lut)
    lut = zeros(256, 1);
    next = 1;
    for v = 0:255
        b = bitget(v, 8:-1:1);
        t = sum(b ~= circshift(b, -1));
        if t <= 2
            lut(v+1) = next;
            next = next + 1;
        else
            lut(v+1) = 59;
        end
    end
end

idx = lut(code(:) + 1);
hst = accumarray(idx, 1, [59 1]);
end