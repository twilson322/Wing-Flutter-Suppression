function model = sectionModel(speed, parameters)
%SECTIONMODEL Linear aeroelastic model of the wing section and its flap actuator at speed speed
%   (m/s). States x = [h; alpha; hDot; alphaDot; lag1; lag2; flap; flapRate], input u = flap command
%   (rad). h is the plunge of the elastic axis, positive down as in Theodorsen's theory, alpha is
%   pitch, nose up, and the flap is positive trailing edge down. Loads are Theodorsen's, with the
%   circulatory part lagged through R. T. Jones' approximation of the Wagner function. Its rates are
%   fixed in reduced time, so in seconds the lag states decay at rate * speed / b.
%   model.accelerationRow and model.accelerationPerFlapAcceleration give the section's accelerations
%   with the flap's acceleration as a separate input, and model.structure holds the mass and
%   stiffness.
section = parameters.section;
rho = parameters.air.density_kgpm3;
semichord = section.semichord_m;
elasticAxis = section.elasticAxis;
hinge = parameters.flap.hinge;
T = wing.model.theodorsenConstants(hinge, elasticAxis);
gain = parameters.aero.wagnerGain;
rate = parameters.aero.wagnerRate * speed / semichord;

mass = section.mass_kgpm;
staticMoment = mass * semichord * section.cgOffset;
pitchInertia = section.inertiaAboutElasticAxis_kgm;
structuralMass = [mass, staticMoment; staticMoment, pitchInertia];
structuralStiffness = diag([mass * section.plungeFrequency_radps^2, ...
    pitchInertia * section.pitchFrequency_radps^2]);
structuralDamping = 2 * section.dampingRatio * ...
    diag([mass * section.plungeFrequency_radps, pitchInertia * section.pitchFrequency_radps]);

% Noncirculatory loads [P; M] = -(Mnc*qdd + Cnc*qd + flapStiffness*beta + Gbd*betaDot +
% Gbdd*betaDdot).
Mnc = rho * semichord^2 * [pi, -pi * semichord * elasticAxis;
    -pi * semichord * elasticAxis, pi * semichord^2 * (1/8 + elasticAxis^2)];
Cnc = rho * semichord^2 * [0, pi * speed; 0, pi * (1/2 - elasticAxis) * speed * semichord];
flapStiffness = rho * semichord^2 * [0; (T.T4 + T.T10) * speed^2];
Gbd = rho * semichord^2 * [-speed * T.T4;
    (T.T1 - T.T8 - (hinge - elasticAxis) * T.T4 + T.T11 / 2) * speed * semichord];
Gbdd = rho * semichord^2 * [-T.T1 * semichord;
    -(T.T7 + (hinge - elasticAxis) * T.T1) * semichord^2];
% Circulatory loads [P; M] = circulatoryForce * Qeff, where Q is the downwash Theodorsen's C(k)
% multiplies: Q = U*alpha + hDot + b*(1/2 - a)*alphaDot + T10/pi*U*beta + b*T11/(2*pi)*betaDot.
circulatoryForce = [-2 * pi * rho * speed * semichord;
    2 * pi * rho * speed * semichord^2 * (elasticAxis + 1/2)];
pitchDownwash = [0, speed];
Qqd = [1, semichord * (1/2 - elasticAxis)];
flapDownwash = T.T10 / pi * speed;
Qbd = semichord * T.T11 / (2 * pi);
direct = 1 - sum(gain);

bandwidth = parameters.actuator.bandwidth_radps;
dampingRatio = parameters.actuator.dampingRatio;
% Rows of the state vector for each quantity, as linear maps of x and u.
qRow = [eye(2), zeros(2, 6)];
qdRow = [zeros(2), eye(2), zeros(2, 4)];
lagRow = [zeros(2, 4), eye(2), zeros(2)];
flapRow = [zeros(1, 6), 1, 0];
flapRateRow = [zeros(1, 7), 1];
flapAccRow = -bandwidth^2 * flapRow - 2 * dampingRatio * bandwidth * flapRateRow;
flapAccInput = bandwidth^2;
QRow = pitchDownwash * qRow + Qqd * qdRow + flapDownwash * flapRow + Qbd * flapRateRow;
QeffRow = direct * QRow + (gain .* rate) * lagRow;

M = structuralMass + Mnc;
% Accelerations of the section with the flap's acceleration kept separate, for the simulation's
% rate-limited actuator, then with the linear actuator substituted for the state-space model.
model.accelerationRow = M \ ...
    (-structuralStiffness * qRow - (structuralDamping + Cnc) * qdRow - flapStiffness * flapRow - ...
    Gbd * flapRateRow + circulatoryForce * QeffRow);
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
model.structure = struct('mass', structuralMass, 'stiffness', structuralStiffness, ...
    'pitchInertia', pitchInertia);
model.qRow = qRow;
model.lagRateRow = repmat(QRow, 2, 1) - diag(rate) * lagRow;
model.terms = struct('Mnc', Mnc, 'Cnc', Cnc, 'Gb', flapStiffness, 'Gbd', Gbd, 'Gbdd', Gbdd, ...
    'Fc', circulatoryForce, 'Qq', pitchDownwash, 'Qqd', Qqd, 'Qb', flapDownwash, 'Qbd', Qbd);
end
