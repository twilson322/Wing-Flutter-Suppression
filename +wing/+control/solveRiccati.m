function X = solveRiccati(A, B, Q, R)
%SOLVERICCATI Stabilizing solution of A'X + XA - XBR^-1B'X + Q = 0 from the stable invariant
%   subspace of the Hamiltonian matrix. Needs (A, B) stabilizable and no Hamiltonian eigenvalues on
%   the imaginary axis.
n = size(A, 1);
H = [A, -B * (R \ B'); -Q, -A'];
[V, D] = eig(H);
stable = real(diag(D)) < 0;
if nnz(stable) ~= n
    error('wing:riccati', 'the Hamiltonian has %d stable eigenvalues, expected %d', nnz(stable), n);
end
V = V(:, stable);
X = real(V(n + 1:end, :) / V(1:n, :));
X = (X + X') / 2;
end
