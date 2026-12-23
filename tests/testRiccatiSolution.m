function testRiccatiSolution()
%The Riccati solver returns a symmetric solution with a small residual and a stabilizing gain on the
%unstable section above flutter, and reproduces the closed form for a scalar system.
X = wing.control.solveRiccati(2, 1, 3, 1);
assert(abs(X - (2 + sqrt(7))) < 1e-10, 'scalar Riccati solution is wrong');
parameters = wing.defaultParameters();
design = wing.control.lqrDesign(parameters, 160);
model = wing.model.sectionModel(160, parameters);
X = design.X;
residual = model.A' * X + X * model.A - X * model.B * (design.R \ model.B') * X + design.Q;
assert(norm(residual, 'fro') < 1e-6 * norm(X, 'fro'), 'Riccati residual is too large');
assert(norm(X - X', 'fro') < 1e-9 * norm(X, 'fro'), 'Riccati solution is not symmetric');
assert(max(real(eig(model.A - model.B * design.gain))) < 0, ...
    'LQR gain does not stabilize the section');
end
