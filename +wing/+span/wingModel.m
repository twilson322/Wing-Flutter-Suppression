function model = wingModel(speed, parameters, span)
%WINGMODEL Aeroelastic model of the whole wing at speed speed (m/s) in modal coordinates. s is
%   wing.span.structure(parameters). Every strip carries the section model's Theodorsen loads with
%   the same lag approximation, so each mode needs one lag state per lag, z' = q - rate * z. States
%   x = [q; qDot; z1; z2; flap lags; flap; flapRate; gust lags], inputs [flapAcceleration; gust
%   velocity, up positive]. Outputs: model.accelerometer (two rows: wingtip accelerations at
%   parameters.output.sensorPosition, up positive), model.rootMoment, model.tip (plunge and twist).
%   Each has C and D matrices.
section = wing.model.sectionModel(speed, parameters);
terms = section.terms;
semichord = parameters.section.semichord_m;
rho = parameters.air.density_kgpm3;
gain = parameters.aero.wagnerGain;
rate = parameters.aero.wagnerRate * speed / semichord;
direct = 1 - sum(gain);
modeCount = numel(span.frequency_radps);
onFlap = span.y >= parameters.span.flapFrom * parameters.span.length_m & ...
    span.y <= parameters.span.flapTo * parameters.span.length_m;

[aeroMass, aeroDamping, circulatoryQ, circulatoryQd] = deal(zeros(modeCount));
[flapForce, flapRateForce, flapAccForce, circulatoryB, circulatoryBd, ...
    gustForce] = deal(zeros(modeCount, 1));
gustRow = 2 * pi * rho * speed * semichord * [1;
    -semichord * (parameters.section.elasticAxis + 0.5)];
for n = 1:numel(span.y)
    shape = span.shape(:, :, n);
    weight = span.weight(n);
    aeroMass = aeroMass + weight * (shape' * terms.Mnc * shape);
    aeroDamping = aeroDamping + weight * (shape' * terms.Cnc * shape);
    circulatoryQ = circulatoryQ + weight * (shape' * terms.Fc) * (terms.Qq * shape);
    circulatoryQd = circulatoryQd + weight * (shape' * terms.Fc) * (terms.Qqd * shape);
    gustForce = gustForce - weight * (shape' * gustRow);
    if onFlap(n)
        flapForce = flapForce - weight * (shape' * terms.Gb);
        flapRateForce = flapRateForce - weight * (shape' * terms.Gbd);
        flapAccForce = flapAccForce - weight * (shape' * terms.Gbdd);
        circulatoryB = circulatoryB + weight * (shape' * terms.Fc) * terms.Qb;
        circulatoryBd = circulatoryBd + weight * (shape' * terms.Fc) * terms.Qbd;
    end
end
stiffness = diag(span.frequency_radps.^2);
damping = diag(2 * parameters.span.dampingRatio * span.frequency_radps);
mass = eye(modeCount) + aeroMass;

lags = numel(gain);
gustLags = numel(parameters.gust.kussnerGain);
gustRate = parameters.gust.kussnerRate * speed / semichord;
size_ = 2 * modeCount + lags * modeCount + lags + 2 + gustLags;
positions = 1:modeCount;
velocities = modeCount + positions;
lagStates = @(lagIndex) 2 * modeCount + (lagIndex - 1) * modeCount + positions;
flapLag = 2 * modeCount + lags * modeCount + (1:lags);
flap = flapLag(end) + 1;
flapRate = flap + 1;
gustLag = flapRate + (1:gustLags);
% C(s)*Q = direct*Q + sum(gain*rate*Q/(s + rate)), and x'/(s + rate) = x - rate*x/(s + rate).
force = zeros(modeCount, size_);
force(:, positions) = -stiffness + direct * circulatoryQ + sum(gain .* rate) * circulatoryQd;
force(:, velocities) = -damping - aeroDamping + direct * circulatoryQd;
force(:, flap) = flapForce + direct * circulatoryB + sum(gain .* rate) * circulatoryBd;
force(:, flapRate) = flapRateForce + direct * circulatoryBd;
for lagIndex = 1:lags
    force(:, lagStates(lagIndex)) = gain(lagIndex) * rate(lagIndex) * ...
        (circulatoryQ - rate(lagIndex) * circulatoryQd);
    force(:, flapLag(lagIndex)) = gain(lagIndex) * rate(lagIndex) * ...
        (circulatoryB - rate(lagIndex) * circulatoryBd);
end
% Kussner's function 1 - sum(gain * exp(-rate t)) as lags driven by the gust.
force(:, gustLag) = gustForce * (parameters.gust.kussnerGain .* gustRate);
acceleration = mass \ force;
A = zeros(size_);
A(positions, velocities) = eye(modeCount);
A(velocities, :) = acceleration;
for lagIndex = 1:lags
    A(lagStates(lagIndex), positions) = eye(modeCount);
    A(lagStates(lagIndex), lagStates(lagIndex)) = -rate(lagIndex) * eye(modeCount);
    A(flapLag(lagIndex), flap) = 1;
    A(flapLag(lagIndex), flapLag(lagIndex)) = -rate(lagIndex);
end
A(flap, flapRate) = 1;
A(gustLag, gustLag) = -diag(gustRate);
B = zeros(size_, 2);
B(velocities, 1) = mass \ flapAccForce;
B(flapRate, 1) = 1;
B(gustLag, 2) = 1;

arm = (parameters.output.sensorPosition(:) - parameters.section.elasticAxis) * semichord;
sensor = -([ones(2, 1), arm] * span.tipShape);
model.A = A;
model.B = B;
model.speed = speed;
model.index = struct('q', positions, 'qd', velocities, 'flap', flap, 'flapRate', flapRate, ...
    'gustLag', gustLag);
model.accelerometer = struct('C', sensor * A(velocities, :), 'D', sensor * B(velocities, :));
% Positive when the wing bends up.
model.rootMoment = zeros(1, size_);
model.rootMoment(positions) = -parameters.span.bendingStiffness_Nm2 * span.rootCurvature;
model.tip = zeros(2, size_);
model.tip(:, positions) = span.tipShape;
end
