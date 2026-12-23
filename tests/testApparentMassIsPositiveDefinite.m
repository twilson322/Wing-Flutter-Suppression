function testApparentMassIsPositiveDefinite()
%The noncirculatory (apparent mass) coefficients of plunge, pitch and flap acceleration in the lift,
%pitching moment and hinge moment form a symmetric positive-definite matrix, as the kinetic energy of the
%air moved by the section must. The model's lift and moment rows are checked against the hinge-moment row
%from Theodorsen's constants.
p = wing.defaultParameters();
model = wing.model.sectionModel(150, p);
t = model.terms;
b = p.section.semichord_m;
rho = p.air.density_kgpm3;
T = wing.model.theodorsenConstants(p.flap.hinge, p.section.elasticAxis);
hingeRow = rho * b^2 * [-T.T1 * b, 2 * T.T13 * b^2, -T.T3 * b^2 / pi];
apparent = [t.Mnc, t.Gbdd; hingeRow];
assert(norm(apparent - apparent', 'fro') < 1e-9 * norm(apparent, 'fro'), 'apparent mass matrix is not symmetric');
assert(all(eig((apparent + apparent') / 2) > 0), 'apparent mass matrix is not positive definite');
end
