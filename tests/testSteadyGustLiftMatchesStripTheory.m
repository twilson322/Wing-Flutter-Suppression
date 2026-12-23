function testSteadyGustLiftMatchesStripTheory()
%TESTSTEADYGUSTLIFTMATCHESSTRIPTHEORY On a nearly rigid wing, a steady upward gust ends up giving
%   the root bending moment of a uniform strip-theory lift, pi * rho * U * chord * gust * span^2 /
%   2.
parameters = wing.defaultParameters();
parameters.span.bendingStiffness_Nm2 = 1e4 * parameters.span.bendingStiffness_Nm2;
parameters.span.torsionStiffness_Nm2 = 1e4 * parameters.span.torsionStiffness_Nm2;
parameters.span.elements = 24;
parameters.span.modes = 40;
speed = 60;
section = wing.span.structure(parameters);
model = wing.span.wingModel(speed, parameters, section);
kept = [1:model.index.flap - 1, model.index.gustLag];
steady = -model.A(kept, kept) \ model.B(kept, 2);
moment = model.rootMoment(kept) * steady;
expected = pi * parameters.air.density_kgpm3 * speed * 2 * parameters.section.semichord_m * ...
    parameters.span.length_m^2 / 2;
assert(abs(moment / expected - 1) < 0.02, 'root moment %.0f, expected %.0f', moment, expected);
end
