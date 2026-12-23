function testBeamModesMatchTheory()
%TESTBEAMMODESMATCHTHEORY With the center of mass on the elastic axis, bending and torsion separate
%   and match the exact frequencies of a uniform cantilever.
parameters = wing.defaultParameters();
parameters.section.cgOffset = 0;
span = parameters.span;
section = wing.span.structure(parameters);
bending = (1.8751040687 / span.length_m)^2 * ...
    sqrt(span.bendingStiffness_Nm2 / parameters.section.mass_kgpm);
torsion = pi / (2 * span.length_m) * ...
    sqrt(span.torsionStiffness_Nm2 / parameters.section.inertiaAboutElasticAxis_kgm);
found = section.frequency_radps(1:2)';
assert(max(abs(found ./ [bending, torsion] - 1)) < 1e-3, 'found %s, expected %s', ...
    mat2str(found, 5), mat2str([bending, torsion], 5));
end
