function [outA] = Convert2Symmetric(A)
%CONVERT2SYMMETRIC Converts any Matrix to a Symmetric Matrix

    outA = tril(A) + tril(A, -1).';

end

