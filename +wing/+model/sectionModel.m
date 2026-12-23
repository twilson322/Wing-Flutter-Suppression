function model = sectionModel(speed, p)
%SECTIONMODEL Linear aeroelastic model of the wing section and its flap actuator at airspeed speed (m/s).
%   States x = [h; alpha; hDot; alphaDot; lag1; lag2; flap; flapRate], input u = flap command (rad).
%   h is the plunge of the elastic axis, positive down as in Theodorsen's theory, alpha is pitch, nose up,
%   and the flap is positive trailing edge down. Loads are Theodorsen's, with the circulatory part lagged
%   through R. T. Jones' approximation of the Wagner function. Its rates are fixed in reduced time, so in
%   seconds the lag states decay at rate * speed / b.
%   model.accelerationRow and model.accelerationPerFlapAcceleration give the section's accelerations with
%   the flap's acceleration as a separate input, and model.structure holds the mass and stiffness.
s = p.section;
rho = p.air.density_kgpm3;
b = s.semichord_m;
a = s.elasticAxis;
c = p.flap.hinge;
U = speed;
T = wing.model.theodorsenConstants(c, a);
gain = p.aero.wagnerGain;
rate = p.aero.wagnerRate * U / b;

m = s.mass_kgpm;
staticMoment = m * b * s.cgOffset;
pitchInertia = s.inertiaAboutElasticAxis_kgm;
Ms = [m, staticMoment; staticMoment, pitchInertia];
Ks = diag([m * s.plungeFrequency_radps^2, pitchInertia * s.pitchFrequency_radps^2]);
Cs = 2 * s.dampingRatio * diag([m * s.plungeFrequency_radps, pitchInertia * s.pitchFrequency_radps]);

% Noncirculatory loads [P; M] = -(Mnc*qdd + Cnc*qd + Gb*beta + Gbd*betaDot + Gbdd*betaDdot).
Mnc = rho * b^2 * [pi, -pi * b * a; -pi * b * a, pi * b^2 * (1/8 + a^2)];
Cnc = rho * b^2 * [0, pi * U; 0, pi * (1/2 - a) * U * b];
Gb = rho * b^2 * [0; (T.T4 + T.T10) * U^2];
Gbd = rho * b^2 * [-U * T.T4; (T.T1 - T.T8 - (c - a) * T.T4 + T.T11 / 2) * U * b];
Gbdd = rho * b^2 * [-T.T1 * b; -(T.T7 + (c - a) * T.T1) * b^2];
% Circulatory loads [P; M] = Fc * Qeff, where Q is the downwash Theodorsen's C(k) multiplies:
% Q = U*alpha + hDot + b*(1/2 - a)*alphaDot + T10/pi*U*beta + b*T11/(2*pi)*betaDot.
Fc = [-2 * pi * rho * U * b; 2 * pi * rho * U * b^2 * (a + 1/2)];
Qq = [0, U];
Qqd = [1, b * (1/2 - a)];
Qb = T.T10 / pi * U;
Qbd = b * T.T11 / (2 * pi);
direct = 1 - sum(gain);

wa = p.actuator.bandwidth_radps;
za = p.actuator.dampingRatio;
% Rows of the state vector for each quantity, as linear maps of x and u.
qRow = [eye(2), zeros(2, 6)];
qdRow = [zeros(2), eye(2), zeros(2, 4)];
lagRow = [zeros(2, 4), eye(2), zeros(2)];
flapRow = [zeros(1, 6), 1, 0];
flapRateRow = [zeros(1, 7), 1];
flapAccRow = -wa^2 * flapRow - 2 * za * wa * flapRateRow;
flapAccInput = wa^2;
QRow = Qq * qRow + Qqd * qdRow + Qb * flapRow + Qbd * flapRateRow;
QeffRow = direct * QRow + (gain .* rate) * lagRow;

M = Ms + Mnc;
% Accelerations of the section with the flap's acceleration kept separate, for the simulation's
% rate-limited actuator, then with the linear actuator substituted for the state-space model.
model.accelerationRow = M \ (-Ks * qRow - (Cs + Cnc) * qdRow - Gb * flapRow - Gbd * flapRateRow + Fc * QeffRow);
model.accelerationPerFlapAcceleration = M \ (-Gbdd);
A = zeros(8);
B = zeros(8, 1);
A(1:2, :) = qdRow;
A(3:4, :) = model.accelerationRow + model.accelerationPerFlapAcceleration * flapAccRow;
B(3:4) = model.accelerationPerFlapAcceleration * flapAccInput;
A(5:6, :) = repmat(QRow, 2, 1) - diag(rate) * lagRow;
A(7, :) = flapRateRow;
A(8, :) = flapAccRow;
B(8) = flapAccInput;

model.A = A;
model.B = B;
model.speed = speed;
model.structure = struct('mass', Ms, 'stiffness', Ks, 'pitchInertia', pitchInertia);
model.qRow = qRow;
model.lagRateRow = repmat(QRow, 2, 1) - diag(rate) * lagRow;
model.terms = struct('Mnc', Mnc, 'Cnc', Cnc, 'Gb', Gb, 'Gbd', Gbd, 'Gbdd', Gbdd, 'Fc', Fc, 'Qq', Qq, 'Qqd', Qqd, 'Qb', Qb, 'Qbd', Qbd);
end
