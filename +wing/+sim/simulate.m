function run = simulate(parameters, speed, gain, initialState, duration, limited)
%SIMULATE Time response of the section at speed (m/s) from state initialState under u = -gain*x,
%   sampled at parameters.control.rate_Hz and held between samples. gain = [] leaves the flap at
%   zero. With limited true the actuator obeys its rate and travel limits: the flap stops at its
%   travel, and its rate cannot exceed the limit, so the flap's acceleration is cut to zero while it
%   is at either. The section's equations take the flap's actual acceleration. Integration is
%   fourth-order Runge-Kutta at parameters.sim.step_s, and the run is logged at 200 Hz.
model = wing.model.sectionModel(speed, parameters);
actuator = parameters.actuator;
step = parameters.sim.step_s;
perControl = round(1 / (parameters.control.rate_Hz * step));
perLog = round(1 / (200 * step));
count = round(duration / step);
x = initialState(:);
command = 0;
logCount = floor(count / perLog) + 1;
run.time = zeros(logCount, 1);
run.state = zeros(logCount, 8);
run.command = zeros(logCount, 1);
logged = 0;
for k = 0:count
    if mod(k, perControl) == 0 && ~isempty(gain)
        command = min(max(-gain * x, -actuator.maxAngle_rad), actuator.maxAngle_rad);
    end
    if mod(k, perLog) == 0
        logged = logged + 1;
        run.time(logged) = k * step;
        run.state(logged, :) = x';
        run.command(logged) = command;
    end
    if k == count
        break
    end
    k1 = derivative(x, command, model, actuator, limited);
    k2 = derivative(x + step / 2 * k1, command, model, actuator, limited);
    k3 = derivative(x + step / 2 * k2, command, model, actuator, limited);
    k4 = derivative(x + step * k3, command, model, actuator, limited);
    x = x + step / 6 * (k1 + 2 * k2 + 2 * k3 + k4);
    if limited
        x(8) = min(max(x(8), -actuator.maxRate_radps), actuator.maxRate_radps);
        if abs(x(7)) >= actuator.maxAngle_rad
            x(7) = sign(x(7)) * actuator.maxAngle_rad;
            if sign(x(8)) == sign(x(7))
                x(8) = 0;
            end
        end
    end
end
run.time = run.time(1:logged);
run.state = run.state(1:logged, :);
run.command = run.command(1:logged);
run.speed = speed;
end

function rate = derivative(x, command, model, actuator, limited)
flapAcceleration = actuator.bandwidth_radps^2 * (command - x(7)) - ...
    2 * actuator.dampingRatio * actuator.bandwidth_radps * x(8);
if limited
    atRate = abs(x(8)) >= actuator.maxRate_radps && sign(flapAcceleration) == sign(x(8));
    atTravel = abs(x(7)) >= actuator.maxAngle_rad && sign(x(8)) == sign(x(7)) && ...
        sign(flapAcceleration) == sign(x(7));
    if atRate || atTravel
        flapAcceleration = 0;
    end
end
rate = [x(3:4);
    model.accelerationRow * x + model.accelerationPerFlapAcceleration * flapAcceleration;
    model.lagRateRow * x;
    x(8);
    flapAcceleration];
end
