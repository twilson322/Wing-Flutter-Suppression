function study = controlStudy(p, flutterSpeed)
%CONTROLSTUDY The fixed-gain LQR designed at p.control.designSpeedFactor times the open-loop flutter speed:
%   the speeds where it keeps the section stable, how it fails above them, its loop margins at the design
%   speed, the flap rate it asks for per degree of pitch disturbance, and, with the actuator's rate and
%   travel limits, the largest initial pitch it recovers at each speed in p.study.speedFactors.
study.parameters = p;
study.flutterSpeed = flutterSpeed;
design = wing.control.lqrDesign(p, p.control.designSpeedFactor * flutterSpeed);
study.gain = design.gain;
study.designSpeed = design.speed;

speeds = 1:0.5:300;
study.speeds = speeds;
study.openGrowth = arrayfun(@(U) max(real(eig(openA(U, p)))), speeds);
study.closedGrowth = arrayfun(@(U) max(real(eig(closedA(U, p, design.gain)))), speeds);
stable = study.closedGrowth < 0;
around = find(speeds >= design.speed, 1);
low = around;
while low > 1 && stable(low - 1)
    low = low - 1;
end
high = around;
while high < numel(speeds) && stable(high + 1)
    high = high + 1;
end
study.stableFrom = refine(@(U) max(real(eig(closedA(U, p, design.gain)))) < 0, speeds(low), speeds(max(low - 1, 1)));
study.stableTo = refine(@(U) max(real(eig(closedA(U, p, design.gain)))) < 0, speeds(high), speeds(min(high + 1, numel(speeds))));
lambda = eig(closedA(study.stableTo + 0.01, p, design.gain));
[~, k] = max(real(lambda));
study.limitFrequency = abs(imag(lambda(k)));
lambda = eig(closedA(study.stableFrom - 0.01, p, design.gain));
[~, k] = max(real(lambda));
study.lowLimitFrequency = abs(imag(lambda(k)));
study.lowLimitGrowth = real(lambda(k));
study.margins = wing.control.loopMargins(wing.model.sectionModel(design.speed, p), design.gain);

% Flap rate per degree of initial pitch, from the linear closed loop at the design speed.
x0 = zeros(8, 1);
x0(2) = p.study.examplePitch_rad;
unlimited = wing.sim.simulate(p, design.speed, design.gain, x0, p.sim.duration_s, false);
study.rateDemand = max(abs(unlimited.state(:, 8))) / p.study.examplePitch_rad;
study.exampleUnlimited = unlimited;
study.exampleLimited = wing.sim.simulate(p, design.speed, design.gain, x0, p.sim.duration_s, true);
study.exampleOpen = wing.sim.simulate(p, design.speed, [], x0, 1, false);

% Largest recovered initial pitch at each speed, by bisection on a log scale.
factors = p.study.speedFactors;
study.speedFactors = factors;
study.recoverable_rad = zeros(size(factors));
for n = 1:numel(factors)
    U = factors(n) * flutterSpeed;
    ok = @(pitch) recovered(p, U, design.gain, pitch);
    lowPitch = p.study.smallestPitch_rad;
    highPitch = p.study.largestPitch_rad;
    if ~ok(lowPitch)
        study.recoverable_rad(n) = 0;
        continue
    end
    if ok(highPitch)
        study.recoverable_rad(n) = highPitch;
        continue
    end
    for iteration = 1:14
        middle = sqrt(lowPitch * highPitch);
        if ok(middle)
            lowPitch = middle;
        else
            highPitch = middle;
        end
    end
    study.recoverable_rad(n) = lowPitch;
end
atDesign = find(abs(factors - p.control.designSpeedFactor) < 1e-9, 1);
if isempty(atDesign)
    error('wing:designSpeedNotSwept', 'p.study.speedFactors must include p.control.designSpeedFactor');
end
study.recoverableAtDesign_rad = study.recoverable_rad(atDesign);
x0(2) = study.recoverableAtDesign_rad;
study.exampleEdge = wing.sim.simulate(p, design.speed, design.gain, x0, p.sim.duration_s, true);
end

function A = closedA(U, p, gain)
model = wing.control.closedLoopModel(U, p, gain);
A = model.A;
end

function ok = recovered(p, U, gain, pitch)
x0 = zeros(8, 1);
x0(2) = pitch;
run = wing.sim.simulate(p, U, gain, x0, p.sim.duration_s, true);
tail = run.time > run.time(end) - 0.5;
ok = all(isfinite(run.state(:))) && max(abs(run.state(tail, 2))) < p.sim.recoveredShare * pitch;
end

function speed = refine(stable, inside, outside)
for n = 1:40
    middle = (inside + outside) / 2;
    if stable(middle)
        inside = middle;
    else
        outside = middle;
    end
end
speed = inside;
end

function A = openA(U, p)
model = wing.model.sectionModel(U, p);
A = model.A;
end
