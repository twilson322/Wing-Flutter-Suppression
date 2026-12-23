function design = lqrDesign(p, speed)
%LQRDESIGN Full-state LQR for the flap command on the section model at speed (m/s). The cost weights
%   plunge, pitch and flap command by the reference sizes in p.control. The gain is fixed: it is used
%   unchanged at every other airspeed.
model = wing.model.sectionModel(speed, p);
c = p.control;
Q = diag([1 / c.plungeReference_m^2, 1 / c.pitchReference_rad^2, zeros(1, 6)]);
R = 1 / c.flapReference_rad^2;
X = wing.control.solveRiccati(model.A, model.B, Q, R);
design.gain = R \ (model.B' * X);
design.speed = speed;
design.Q = Q;
design.R = R;
design.X = X;
end
