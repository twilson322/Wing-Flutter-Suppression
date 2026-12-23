function testInVacuoFrequencies()
%Without air the section vibrates at the coupled frequencies of its mass and stiffness, and with the
%center of mass on the elastic axis exactly at the plunge and pitch frequencies of the parameters.
p = wing.defaultParameters();
p.air.density_kgpm3 = 0;
model = wing.model.sectionModel(100, p);
lambda = eig(model.A(1:4, 1:4));
expected = sort(sqrt(eig(model.structure.mass \ model.structure.stiffness)));
found = sort(unique(round(abs(imag(lambda)) * 1e9) / 1e9));
assert(max(abs(found - expected) ./ expected) < 1e-9, 'in vacuo frequencies differ from the structure''s');
p.section.cgOffset = 0;
model = wing.model.sectionModel(100, p);
found = sort(unique(round(abs(imag(eig(model.A(1:4, 1:4)))) * 1e9) / 1e9));
target = sort([p.section.plungeFrequency_radps; p.section.pitchFrequency_radps]);
assert(max(abs(found - target) ./ target) < 1e-9, 'uncoupled frequencies differ from the parameters');
end
