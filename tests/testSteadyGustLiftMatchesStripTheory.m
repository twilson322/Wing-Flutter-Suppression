function testSteadyGustLiftMatchesStripTheory()
%TESTSTEADYGUSTLIFTMATCHESSTRIPTHEORY On a nearly rigid wing, a steady upward gust ends up giving the root
%   bending moment of a uniform strip-theory lift, pi * rho * U * chord * gust * span^2 / 2.
p = wing.defaultParameters();
p.span.bendingStiffness_Nm2 = 1e4 * p.span.bendingStiffness_Nm2;
p.span.torsionStiffness_Nm2 = 1e4 * p.span.torsionStiffness_Nm2;
p.span.elements = 24;
p.span.modes = 40;
U = 60;
s = wing.span.structure(p);
model = wing.span.wingModel(U, p, s);
kept = [1:model.index.flap - 1, model.index.gustLag];
steady = -model.A(kept, kept) \ model.B(kept, 2);
moment = model.rootMoment(kept) * steady;
expected = pi * p.air.density_kgpm3 * U * 2 * p.section.semichord_m * p.span.length_m^2 / 2;
assert(abs(moment / expected - 1) < 0.02, 'root moment %.0f, expected %.0f', moment, expected);
end
