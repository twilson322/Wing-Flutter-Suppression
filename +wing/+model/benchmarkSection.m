function q = benchmarkSection(p)
%BENCHMARKSECTION The benchmark airfoil in dimensional form with b = 1 m, rho = 1 kg/m^3 and a pitch
%   frequency of 1 rad/s, so that airspeed in m/s equals the published speed index U / (b * omega_alpha).
k = p.benchmark;
q = p;
q.air.density_kgpm3 = 1;
q.section.semichord_m = 1;
q.section.elasticAxis = k.elasticAxis;
q.section.cgOffset = k.cgOffset;
q.section.mass_kgpm = k.massRatio * pi;
q.section.inertiaAboutElasticAxis_kgm = q.section.mass_kgpm * k.radiusOfGyration^2;
q.section.pitchFrequency_radps = 1;
q.section.plungeFrequency_radps = k.frequencyRatio;
q.section.dampingRatio = 0;
end
