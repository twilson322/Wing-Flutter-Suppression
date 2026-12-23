function testBeamModesMatchTheory()
%TESTBEAMMODESMATCHTHEORY With the center of mass on the elastic axis, bending and torsion separate and
%   match the exact frequencies of a uniform cantilever.
p = wing.defaultParameters();
p.section.cgOffset = 0;
c = p.span;
s = wing.span.structure(p);
bending = (1.8751040687 / c.length_m)^2 * sqrt(c.bendingStiffness_Nm2 / p.section.mass_kgpm);
torsion = pi / (2 * c.length_m) * sqrt(c.torsionStiffness_Nm2 / p.section.inertiaAboutElasticAxis_kgm);
found = s.frequency_radps(1:2)';
assert(max(abs(found ./ [bending, torsion] - 1)) < 1e-3, 'found %s, expected %s', mat2str(found, 5), mat2str([bending, torsion], 5));
end
