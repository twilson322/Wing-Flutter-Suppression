function model = closedLoopModel(speed, parameters, gain)
%CLOSEDLOOPMODEL The section at speed (m/s) with the fixed gain u = -gain*x and linear actuator.
model = wing.model.sectionModel(speed, parameters);
model.A = model.A - model.B * gain;
end
