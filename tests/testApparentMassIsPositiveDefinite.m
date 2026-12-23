function testApparentMassIsPositiveDefinite()
%The noncirculatory (apparent mass) coefficients of plunge, pitch and flap acceleration in the lift,
%pitching moment and hinge moment form a symmetric positive-definite matrix, as the kinetic energy
%of the air moved by the section must. The model's lift and moment rows are checked against the
%hinge-moment row from Theodorsen's constants.
parameters = wing.defaultParameters();
model = wing.model.sectionModel(150, parameters);
terms = model.terms;
semichord = parameters.section.semichord_m;
rho = parameters.air.density_kgpm3;
T = wing.model.theodorsenConstants(parameters.flap.hinge, parameters.section.elasticAxis);
hingeRow = rho * semichord^2 * [-T.T1 * semichord, 2 * T.T13 * semichord^2, ...
    -T.T3 * semichord^2 / pi];
apparent = [terms.Mnc, terms.Gbdd; hingeRow];
assert(norm(apparent - apparent', 'fro') < 1e-9 * norm(apparent, 'fro'), ...
    'apparent mass matrix is not symmetric');
assert(all(eig((apparent + apparent') / 2) > 0), 'apparent mass matrix is not positive definite');
end
