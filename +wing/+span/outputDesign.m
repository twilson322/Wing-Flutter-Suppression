function design = outputDesign(speed, parameters, span)
%OUTPUTDESIGN Sampled output-feedback controller for the wing at airspeed speed (m/s): a Kalman
%   filter on the two wingtip accelerometers and LQR gains on its state, at
%   parameters.output.rate_Hz. The design model keeps the first parameters.output.designModes modes
%   and adds the actuator and a first-order vertical gust. The command uses the state predicted from
%   the previous sample, so the controller has a whole sample to compute in. Run it as
%     command = -K * xHat; xHat = A * xHat + B * command + L * (measured - C * xHat - D * command).
output = parameters.output;
kept = span;
kept.shape = span.shape(:, 1:output.designModes, :);
kept.frequency_radps = span.frequency_radps(1:output.designModes);
kept.tipShape = span.tipShape(:, 1:output.designModes);
kept.rootCurvature = span.rootCurvature(1:output.designModes);
model = wing.span.wingModel(speed, parameters, kept);
index = model.index;
n = size(model.A, 1) + 1;
actuator = parameters.actuator;
actuatorRow = zeros(1, n);
actuatorRow([index.flap, index.flapRate]) = [-actuator.bandwidth_radps^2, ...
    -2 * actuator.dampingRatio * actuator.bandwidth_radps];
A = [model.A, model.B(:, 2); zeros(1, n - 1), -speed / output.gustLength_m];
A(1:n - 1, :) = A(1:n - 1, :) + model.B(:, 1) * actuatorRow;
B = [model.B(:, 1) * actuator.bandwidth_radps^2; 0];
C = [model.accelerometer.C, model.accelerometer.D(:, 2)] + ...
    model.accelerometer.D(:, 1) * actuatorRow;
D = model.accelerometer.D(:, 1) * actuator.bandwidth_radps^2;

step = 1 / output.rate_Hz;
noise = zeros(n);
noise(n, n) = 2 * speed / output.gustLength_m * output.gustSd_mps^2;
block = expm([-A, noise; zeros(n), A'] * step);
design.A = block(n + 1:end, n + 1:end)';
processNoise = design.A * block(1:n, n + 1:end);
augmented = expm([A, B; zeros(1, n + 1)] * step);
design.B = augmented(1:n, n + 1);
design.C = C;
design.D = D;

weight = zeros(n);
tip = [model.tip, zeros(2, 1)];
weight = weight + tip(1, :)' * tip(1, :) / output.tipReference_m^2 + ...
    tip(2, :)' * tip(2, :) / output.twistReference_rad^2;
effort = 1 / output.flapReference_rad^2;
X = wing.control.solveDiscreteRiccati(design.A, design.B, weight * step, effort * step);
design.K = (effort * step + design.B' * X * design.B) \ (design.B' * X * design.A);
sensorNoise = output.accelerometerNoise_mps2^2 * eye(2);
P = wing.control.solveDiscreteRiccati(design.A', C', ...
    (processNoise + processNoise') / 2 + 1e-14 * eye(n), sensorNoise);
design.L = design.A * P * C' / (sensorNoise + C * P * C');
design.speed = speed;
end
