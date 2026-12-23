function testInVacuoFrequencies()
%Without air the section vibrates at the coupled frequencies of its mass and stiffness, and with the
%center of mass on the elastic axis exactly at the plunge and pitch frequencies of the parameters.
parameters = wing.defaultParameters();
parameters.air.density_kgpm3 = 0;
model = wing.model.sectionModel(100, parameters);
lambda = eig(model.A(1:4, 1:4));
expected = sort(sqrt(eig(model.structure.mass \ model.structure.stiffness)));
found = sort(unique(round(abs(imag(lambda)) * 1e9) / 1e9));
assert(max(abs(found - expected) ./ expected) < 1e-9, ...
    'in vacuo frequencies differ from the structure''s');
parameters.section.cgOffset = 0;
model = wing.model.sectionModel(100, parameters);
found = sort(unique(round(abs(imag(eig(model.A(1:4, 1:4)))) * 1e9) / 1e9));
target = sort([parameters.section.plungeFrequency_radps; parameters.section.pitchFrequency_radps]);
assert(max(abs(found - target) ./ target) < 1e-9, ...
    'uncoupled frequencies differ from the parameters');
end
