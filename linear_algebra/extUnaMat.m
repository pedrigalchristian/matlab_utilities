function [Ag, Bg, Cg] = extUnaMat(A, B, C, u)
%EXTUNAMAT Partition a state-space model into accessible and inaccessible states.
%   [Ag, Bg, Cg] = EXTUNAMAT(A, B, C, u) reorders the states so the
%   accessible (measured) states come first and the inaccessible states
%   listed in u come last, then splits the matrices into blocks. This is
%   the partitioning used to design a reduced-order observer.
%
%   Inputs:
%     A - [n x n] state matrix.
%     B - [n x m] input matrix.
%     C - [p x n] output matrix.
%     u - Indices (1..n) of the inaccessible states.
%
%   Outputs (structs):
%     Ag.Ar  - Reordered A (P*A*P).
%     Ag.Aaa - Rows and columns of accessible states.
%     Ag.Aau - Accessible rows, inaccessible columns.
%     Ag.Aua - Inaccessible rows, accessible columns.
%     Ag.Auu - Rows and columns of inaccessible states.
%     Bg.Br, Bg.Ba, Bg.Bu - Reordered B and its accessible/inaccessible rows.
%     Cg.Cr, Cg.Ca, Cg.Cu - Reordered C and its accessible/inaccessible columns.
%
%   Note: Ar is computed as P*A*P. The correct similarity transform is
%   P*A*P'; the two agree only when the reordering is its own inverse
%   (e.g. u = 2 with three states) and differ otherwise (e.g. u = 1 with
%   three states). Likewise Cr should be C*P'.
%
% Worked example for A alone (older signature):
%   [Aaa, Auu, Aau, Aua, Ar] = extUnaMat(A, [2])
% A =      1     2     3
%          4     5     6
%          7     8     9
% u = [2] % Second state in unaccessible state
% a = [1, 3] % Remaining states are accessible
%
% Aaa = [1, 3; 7, 9];
% Auu = [5];
% Aau = [2; 8];
% Aua = [4, 6];


    % Check if square
    if ~(width(A) == height(A))
    
        error("Matrix must be square");
    
    end

    % Number of states
    s = width(A);
    
    % Check if u is valid
    for i = 1:length(u)
        if (rem(u(i), 1) ~= 0) || (u(i) <= 0) || u(i) > s
            error("u must contain all positive integers less than " + ...
                "size of A")
        end
    end
    
    % Extract Numbers given u
    tot = 1:s;
    % % Built in MATLAB function that removes all integers of 'u' in 'tot'
    % a = setdiff(tot, u);
    % Alternate impl
    a = [];
    for i = 1:length(tot)
        % If the element i in tot is not equal to any element in u
        if ~any(tot(i) == u)
            a(end + 1) = tot(i);
        end
    end

    % a = [tot(1:u-1), tot(u+1:s)];
    
    % Form permutation matrix
    P = zeros(s);
    % Update accessible states
    for i = 1:length(a)
        P(i, a(i)) = 1;
    end
    % Update inaccessible states
    for i = 1:length(u)
        P(i + length(a), u(i)) = 1;
    end
    
    % Create new matrix 
    Ag.Ar = P*A*P;
    
    % Extract the four matrices
    Ag.Aaa = Ag.Ar(1:length(a), 1:length(a));
    Ag.Aua = Ag.Ar(length(a) + 1: end, 1:length(a));
    Ag.Aau = Ag.Ar(1:length(a), length(a) + 1: end);
    Ag.Auu = Ag.Ar(length(a) + 1: end,length(a) + 1: end);

    % Applying the same scenario for matrix B and C
    % For B, it is simply row permutations (Ar = P*A)
    Bg.Br = P*B;
    Bg.Ba = Bg.Br(1:length(a), :);
    Bg.Bu = Bg.Br(length(a) + 1:end, :);

    % For C, it is simply column permutations (Ar = A*P)
    % Assumes single output...
    Cg.Cr = C*P;
    Cg.Ca = Cg.Cr(:, 1:length(a));
    Cg.Cu = Cg.Cr(:, length(a) + 1:end);


