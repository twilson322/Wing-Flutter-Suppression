function testDiscreteRiccati()
%TESTDISCRETERICCATI The doubling solver satisfies the discrete Riccati equation and gives a stable
%   loop on random systems, including unstable ones.
randn('state', 3); %#ok<RAND>
for n = [2, 5, 12]
    A = randn(n);
    A = 1.1 * A / max(abs(eig(A)));
    B = randn(n, 2);
    Q = eye(n);
    R = diag([1, 0.1]);
    X = wing.control.solveDiscreteRiccati(A, B, Q, R);
    gain = (R + B' * X * B) \ (B' * X * A);
    residual = A' * X * A - X - A' * X * B * gain + Q;
    assert(norm(residual, 'fro') < 1e-7 * norm(X, 'fro'), 'residual %g for %d states', ...
        norm(residual, 'fro') / norm(X, 'fro'), n);
    assert(max(abs(eig(A - B * gain))) < 1, 'the closed loop is unstable for %d states', n);
end
end
