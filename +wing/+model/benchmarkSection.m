function result = benchmarkSection(parameters)
%BENCHMARKSECTION The benchmark airfoil in dimensional form with b = 1 m, rho = 1 kg/m^3 and a pitch
%   frequency of 1 rad/s, so that airspeed in m/s equals the published speed index U / (b *
%   omega_alpha).
benchmark = parameters.benchmark;
result = parameters;
result.air.density_kgpm3 = 1;
result.section.semichord_m = 1;
result.section.elasticAxis = benchmark.elasticAxis;
result.section.cgOffset = benchmark.cgOffset;
result.section.mass_kgpm = benchmark.massRatio * pi;
result.section.inertiaAboutElasticAxis_kgm = result.section.mass_kgpm * ...
    benchmark.radiusOfGyration^2;
result.section.pitchFrequency_radps = 1;
result.section.plungeFrequency_radps = benchmark.frequencyRatio;
result.section.dampingRatio = 0;
end
