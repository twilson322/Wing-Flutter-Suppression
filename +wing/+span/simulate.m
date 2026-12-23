function run = simulate(plant, controller, p, options)
%SIMULATE Wing response with the actuator's rate and travel limits, for several gusts at once.
%   options.gust(time) returns a row of upward gust speeds (m/s), one per simulated wing.
%   options.duration_s, options.initial (states by wings), options.play_rad (freeplay in the flap drive,
%   0 for none), options.noise (accelerometer noise, m/s^2) and options.wings set the rest. An empty
%   controller leaves the flap still.
%   Between steps of p.sim.step_s the wing's linear part is stepped exactly for a held flap acceleration.
a = p.actuator;
step = p.sim.step_s;
wings = options.wings;
n = size(plant.A, 1);
i = plant.index;
block = expm([plant.A, plant.B; zeros(2, n + 2)] * step);
Ad = block(1:n, 1:n);
Bd = block(1:n, n + 1:end);
x = options.initial;
drive = zeros(2, wings);
play = zeros(1, wings);
estimate = [];
if ~isempty(controller)
    estimate = zeros(size(controller.A, 1), wings);
end
command = zeros(1, wings);
flapAcceleration = zeros(1, wings);
perControl = round(1 / (p.output.rate_Hz * step));
perLog = round(1 / (500 * step));
count = round(options.duration_s / step);
logCount = floor(count / perLog) + 1;
[run.rootMoment, run.flap, run.flapRate, run.tipPlunge, run.tipTwist] = deal(zeros(logCount, wings));
run.time = (0:logCount - 1)' * perLog * step;
run.gust = zeros(logCount, wings);
run.modes = zeros(logCount, numel(i.q), wings);
logged = 0;
for k = 0:count
    gust = options.gust(k * step);
    if ~isempty(controller) && mod(k, perControl) == 0
        measured = plant.accelerometer.C * x + plant.accelerometer.D * [flapAcceleration; gust] + options.noise * randn(2, wings);
        command = min(max(-controller.K * estimate, -a.maxAngle_rad), a.maxAngle_rad);
        estimate = controller.A * estimate + controller.B * command + controller.L * (measured - controller.C * estimate - controller.D * command);
    end
    if mod(k, perLog) == 0
        logged = logged + 1;
        run.rootMoment(logged, :) = plant.rootMoment * x;
        run.flap(logged, :) = x(i.flap, :);
        run.flapRate(logged, :) = x(i.flapRate, :);
        tip = plant.tip * x;
        run.tipPlunge(logged, :) = tip(1, :);
        run.tipTwist(logged, :) = tip(2, :);
        run.gust(logged, :) = gust;
        run.modes(logged, :, :) = reshape(x(i.q, :), 1, numel(i.q), wings);
    end
    % The drive is the actuator; without play the flap is fixed to it.
    acceleration = a.bandwidth_radps^2 * (command - drive(1, :)) - 2 * a.dampingRatio * a.bandwidth_radps * drive(2, :);
    before = drive(2, :);
    drive(2, :) = min(max(drive(2, :) + acceleration * step, -a.maxRate_radps), a.maxRate_radps);
    drive(1, :) = drive(1, :) + (before + drive(2, :)) / 2 * step;
    stopped = abs(drive(1, :)) >= a.maxAngle_rad;
    drive(1, stopped) = sign(drive(1, stopped)) * a.maxAngle_rad;
    drive(2, stopped & sign(drive(2, :)) == sign(drive(1, :))) = 0;
    if options.play_rad > 0
        play = min(max(play, drive(1, :) - options.play_rad / 2), drive(1, :) + options.play_rad / 2);
        w = p.freeplay.hingeBandwidth_radps;
        flapAcceleration = w^2 * (play - x(i.flap, :)) - 2 * w * x(i.flapRate, :);
    else
        flapAcceleration = (drive(2, :) - before) / step;
    end
    x = Ad * x + Bd * [flapAcceleration; gust];
end
run.finalState = x;
end
