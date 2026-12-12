function [out] = GetIndicesOfSymmetricMatrix(size)
%GETINDICESOFSYMMETRICMATRIX Linear indices of the lower triangle of a square matrix.
%   out = GETINDICESOFSYMMETRICMATRIX(size) returns the column-major linear
%   indices of the diagonal and lower-triangle entries of a [size x size]
%   matrix: the n(n+1)/2 independent entries of a symmetric matrix.
%
%   Example:
%     GetIndicesOfSymmetricMatrix(2)   % returns [1; 2; 4]
%
%   See also CONVERT2SYMMETRIC.
ordered_list = 1:size^2;
tmp_eye = tril(reshape(ordered_list, [size, size]));
tmp_eye = unique(tmp_eye);
out = tmp_eye(2:end);
end

