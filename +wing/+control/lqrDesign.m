function design = lqrDesign(parameters, speed)
%LQRDESIGN Full-state LQR for the flap command on the section model at speed (m/s). The cost weights
%   plunge, pitch and flap command by the reference sizes in parameters.control. The gain is fixed:
%   it is used unchanged at every other airspeed.
model = wing.model.sectionModel(speed, parameters);
control = parameters.control;
Q = diag([1 / control.plungeReference_m^2, 1 / control.pitchReference_rad^2, zeros(1, 6)]);
R = 1 / control.flapReference_rad^2;
X = wing.control.solveRiccati(model.A, model.B, Q, R);
design.gain = R \ (model.B' * X);
design.speed = speed;
design.Q = Q;
design.R = R;
design.X = X;
end
