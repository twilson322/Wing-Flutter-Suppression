function model = wingModel(speed, p, s)
%WINGMODEL Aeroelastic model of the whole wing at airspeed speed (m/s) in modal coordinates.
%   s is wing.span.structure(p). Every strip carries the section model's Theodorsen loads with the same
%   lag approximation, so each mode needs one lag state per lag, z' = q - rate * z.
%   States x = [q; qDot; z1; z2; flap lags; flap; flapRate; gust lags], inputs [flapAcceleration; gust
%   velocity, up positive].
%   Outputs: model.accelerometer (two rows: wingtip accelerations at p.output.sensorPosition, up
%   positive), model.rootMoment, model.tip (plunge and twist). Each has C and D matrices.
section = wing.model.sectionModel(speed, p);
t = section.terms;
U = speed;
b = p.section.semichord_m;
rho = p.air.density_kgpm3;
gain = p.aero.wagnerGain;
rate = p.aero.wagnerRate * U / b;
direct = 1 - sum(gain);
m = numel(s.frequency_radps);
onFlap = s.y >= p.span.flapFrom * p.span.length_m & s.y <= p.span.flapTo * p.span.length_m;

[Ma, Ca, circulatoryQ, circulatoryQd] = deal(zeros(m));
[flapForce, flapRateForce, flapAccForce, circulatoryB, circulatoryBd, gustForce] = deal(zeros(m, 1));
gustRow = 2 * pi * rho * U * b * [1; -b * (p.section.elasticAxis + 0.5)];
for n = 1:numel(s.y)
    N = s.shape(:, :, n);
    w = s.weight(n);
    Ma = Ma + w * (N' * t.Mnc * N);
    Ca = Ca + w * (N' * t.Cnc * N);
    circulatoryQ = circulatoryQ + w * (N' * t.Fc) * (t.Qq * N);
    circulatoryQd = circulatoryQd + w * (N' * t.Fc) * (t.Qqd * N);
    gustForce = gustForce - w * (N' * gustRow);
    if onFlap(n)
        flapForce = flapForce - w * (N' * t.Gb);
        flapRateForce = flapRateForce - w * (N' * t.Gbd);
        flapAccForce = flapAccForce - w * (N' * t.Gbdd);
        circulatoryB = circulatoryB + w * (N' * t.Fc) * t.Qb;
        circulatoryBd = circulatoryBd + w * (N' * t.Fc) * t.Qbd;
    end
end
stiffness = diag(s.frequency_radps.^2);
damping = diag(2 * p.span.dampingRatio * s.frequency_radps);
mass = eye(m) + Ma;

lags = numel(gain);
gustLags = numel(p.gust.kussnerGain);
gustRate = p.gust.kussnerRate * U / b;
size_ = 2 * m + lags * m + lags + 2 + gustLags;
q = 1:m;
qd = m + q;
z = @(i) 2 * m + (i - 1) * m + q;
flapLag = 2 * m + lags * m + (1:lags);
flap = flapLag(end) + 1;
flapRate = flap + 1;
gustLag = flapRate + (1:gustLags);
% C(s)*Q = direct*Q + sum(gain*rate*Q/(s + rate)), and x'/(s + rate) = x - rate*x/(s + rate).
force = zeros(m, size_);
force(:, q) = -stiffness + direct * circulatoryQ + sum(gain .* rate) * circulatoryQd;
force(:, qd) = -damping - Ca + direct * circulatoryQd;
force(:, flap) = flapForce + direct * circulatoryB + sum(gain .* rate) * circulatoryBd;
force(:, flapRate) = flapRateForce + direct * circulatoryBd;
for i = 1:lags
    force(:, z(i)) = gain(i) * rate(i) * (circulatoryQ - rate(i) * circulatoryQd);
    force(:, flapLag(i)) = gain(i) * rate(i) * (circulatoryB - rate(i) * circulatoryBd);
end
% Kussner's function 1 - sum(gain * exp(-rate t)) as lags driven by the gust.
force(:, gustLag) = gustForce * (p.gust.kussnerGain .* gustRate);
acceleration = mass \ force;
A = zeros(size_);
A(q, qd) = eye(m);
A(qd, :) = acceleration;
for i = 1:lags
    A(z(i), q) = eye(m);
    A(z(i), z(i)) = -rate(i) * eye(m);
    A(flapLag(i), flap) = 1;
    A(flapLag(i), flapLag(i)) = -rate(i);
end
A(flap, flapRate) = 1;
A(gustLag, gustLag) = -diag(gustRate);
B = zeros(size_, 2);
B(qd, 1) = mass \ flapAccForce;
B(flapRate, 1) = 1;
B(gustLag, 2) = 1;

arm = (p.output.sensorPosition(:) - p.section.elasticAxis) * b;
sensor = -([ones(2, 1), arm] * s.tipShape);
model.A = A;
model.B = B;
model.speed = speed;
model.index = struct('q', q, 'qd', qd, 'flap', flap, 'flapRate', flapRate, 'gustLag', gustLag);
model.accelerometer = struct('C', sensor * A(qd, :), 'D', sensor * B(qd, :));
% Positive when the wing bends up.
model.rootMoment = zeros(1, size_);
model.rootMoment(q) = -p.span.bendingStiffness_Nm2 * s.rootCurvature;
model.tip = zeros(2, size_);
model.tip(:, q) = s.tipShape;
end
