function study = controlStudy(parameters, flutterSpeed)
%CONTROLSTUDY The fixed-gain LQR designed at parameters.control.designSpeedFactor times the
%   open-loop flutter speed: the speeds where it keeps the section stable, how it fails above them,
%   its loop margins at the design speed, the flap rate it asks for per degree of pitch disturbance,
%   and, with the actuator's rate and travel limits, the largest initial pitch it recovers at each
%   speed in parameters.study.speedFactors.
study.parameters = parameters;
study.flutterSpeed = flutterSpeed;
design = wing.control.lqrDesign(parameters, parameters.control.designSpeedFactor * flutterSpeed);
study.gain = design.gain;
study.designSpeed = design.speed;

speeds = 1:0.5:300;
study.speeds = speeds;
study.openGrowth = arrayfun(@(speed) max(real(eig(openA(speed, parameters)))), speeds);
study.closedGrowth = arrayfun(@(speed) max(real(eig(closedA(speed, parameters, design.gain)))), ...
    speeds);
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
study.stableFrom = refine(@(speed) max(real(eig(closedA(speed, parameters, design.gain)))) < 0, ...
    speeds(low), speeds(max(low - 1, 1)));
study.stableTo = refine(@(speed) max(real(eig(closedA(speed, parameters, design.gain)))) < 0, ...
    speeds(high), speeds(min(high + 1, numel(speeds))));
lambda = eig(closedA(study.stableTo + 0.01, parameters, design.gain));
[~, fastest] = max(real(lambda));
study.limitFrequency = abs(imag(lambda(fastest)));
lambda = eig(closedA(study.stableFrom - 0.01, parameters, design.gain));
[~, fastest] = max(real(lambda));
study.lowLimitFrequency = abs(imag(lambda(fastest)));
study.lowLimitGrowth = real(lambda(fastest));
study.margins = wing.control.loopMargins(wing.model.sectionModel(design.speed, parameters), ...
    design.gain);

% Flap rate per degree of initial pitch, from the linear closed loop at the design speed.
initialState = zeros(8, 1);
initialState(2) = parameters.study.examplePitch_rad;
unlimited = wing.sim.simulate(parameters, design.speed, design.gain, initialState, ...
    parameters.sim.duration_s, false);
study.rateDemand = max(abs(unlimited.state(:, 8))) / parameters.study.examplePitch_rad;
study.exampleUnlimited = unlimited;
study.exampleLimited = wing.sim.simulate(parameters, design.speed, design.gain, initialState, ...
    parameters.sim.duration_s, true);
study.exampleOpen = wing.sim.simulate(parameters, design.speed, [], initialState, 1, false);

% Largest recovered initial pitch at each speed, by bisection on a log scale.
factors = parameters.study.speedFactors;
study.speedFactors = factors;
study.recoverable_rad = zeros(size(factors));
for factorIndex = 1:numel(factors)
    speed = factors(factorIndex) * flutterSpeed;
    recovers = @(pitch) recovered(parameters, speed, design.gain, pitch);
    lowPitch = parameters.study.smallestPitch_rad;
    highPitch = parameters.study.largestPitch_rad;
    if ~recovers(lowPitch)
        study.recoverable_rad(factorIndex) = 0;
        continue
    end
    if recovers(highPitch)
        study.recoverable_rad(factorIndex) = highPitch;
        continue
    end
    for iteration = 1:14
        middle = sqrt(lowPitch * highPitch);
        if recovers(middle)
            lowPitch = middle;
        else
            highPitch = middle;
        end
    end
    study.recoverable_rad(factorIndex) = lowPitch;
end
atDesign = find(abs(factors - parameters.control.designSpeedFactor) < 1e-9, 1);
if isempty(atDesign)
    error('wing:designSpeedNotSwept', ...
        'p.study.speedFactors must include p.control.designSpeedFactor');
end
study.recoverableAtDesign_rad = study.recoverable_rad(atDesign);
initialState(2) = study.recoverableAtDesign_rad;
study.exampleEdge = wing.sim.simulate(parameters, design.speed, design.gain, initialState, ...
    parameters.sim.duration_s, true);
end

function A = closedA(speed, parameters, gain)
model = wing.control.closedLoopModel(speed, parameters, gain);
A = model.A;
end

function success = recovered(parameters, speed, gain, pitch)
initialState = zeros(8, 1);
initialState(2) = pitch;
run = wing.sim.simulate(parameters, speed, gain, initialState, parameters.sim.duration_s, true);
tail = run.time > run.time(end) - 0.5;
success = all(isfinite(run.state(:))) && ...
    max(abs(run.state(tail, 2))) < parameters.sim.recoveredShare * pitch;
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

function A = openA(speed, parameters)
model = wing.model.sectionModel(speed, parameters);
A = model.A;
end
