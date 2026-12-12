function [nV, d] = normc(V)
% Normalizes the column vectors of a given eigenbasis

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