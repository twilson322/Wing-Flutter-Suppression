function model = closedLoopModel(speed, p, gain)
%CLOSEDLOOPMODEL The section at speed (m/s) with the fixed gain u = -gain*x and linear actuator.
model = wing.model.sectionModel(speed, p);
model.A = model.A - model.B * gain;
end
