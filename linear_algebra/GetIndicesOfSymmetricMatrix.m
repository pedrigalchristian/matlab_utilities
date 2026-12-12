function [out] = GetIndicesOfSymmetricMatrix(size)
%GETINDICESOFSYMMETRICMATRIX Return the indices of a symmetic matrix,
% which only includes the lower triangle and the diagonal of the matrix
ordered_list = 1:size^2;
tmp_eye = tril(reshape(ordered_list, [size, size]));
tmp_eye = unique(tmp_eye);
out = tmp_eye(2:end);
end

