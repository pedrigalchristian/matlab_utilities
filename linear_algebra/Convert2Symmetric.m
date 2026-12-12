function [outA] = Convert2Symmetric(A)
%CONVERT2SYMMETRIC Make a symmetric matrix from the lower triangle of A.
%   outA = CONVERT2SYMMETRIC(A) keeps the diagonal and lower triangle of A
%   and mirrors the lower triangle into the upper triangle. The upper
%   triangle of A is ignored. Works for numeric and symbolic matrices, e.g.
%   to build a symmetric Riccati matrix from sym('S', [n n]).
%
%   Example:
%     Convert2Symmetric([1 9; 2 3])   % returns [1 2; 2 3]

    outA = tril(A) + tril(A, -1).';

end

