function [nV, d] = normc(V)
%NORMC Scale each column of a matrix by its largest entry.
%   [nV, d] = NORMC(V) divides every column of V by that column's maximum
%   value, so the largest entry of each column becomes 1. Useful for
%   presenting eigenvectors in a readable form.
%
%   Inputs:
%     V  - [n x k] matrix, e.g. eigenvectors from [V, D] = eig(A).
%
%   Outputs:
%     nV - [n x k] scaled matrix.
%     d  - [1 x k] scale factor used for each column.
%
%   Note: uses max(), not max(abs()), so a column whose entries are all
%   negative is scaled by its least negative value. Shadows the Deep
%   Learning Toolbox function of the same name (which normalizes to unit
%   length).
%
%   Example:
%     [V, ~] = eig([2 1; 1 2]);
%     nV = normc(V)

    % Init nV
    n = width(V);
    nV = zeros(height(V), n);
    d = zeros(1, n);

    % Normalize per column
    for i = 1:n
        d(i) = max(V(:,i));
        nV(:, i) = V(:, i)/d(i);
       
    end

end