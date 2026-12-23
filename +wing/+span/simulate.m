function run = simulate(plant, controller, parameters, options)
%SIMULATE Wing response with the actuator's rate and travel limits, for several gusts at once.
%   options.gust(time) returns a row of upward gust speeds (m/s), one per simulated wing.
%   options.duration_s, options.initial (states by wings), options.play_rad (freeplay in the flap
%   drive, 0 for none), options.noise (accelerometer noise, m/s^2) and options.wings set the rest.
%   An empty controller leaves the flap still. Between steps of parameters.sim.step_s the wing's
%   linear part is stepped exactly for a held flap acceleration.
actuator = parameters.actuator;
step = parameters.sim.step_s;
wings = options.wings;
n = size(plant.A, 1);
index = plant.index;
block = expm([plant.A, plant.B; zeros(2, n + 2)] * step);
Ad = block(1:n, 1:n);
Bd = block(1:n, n + 1:end);
initial = options.initial;
drive = zeros(2, wings);
play = zeros(1, wings);
estimate = [];
if ~isempty(controller)
    estimate = zeros(size(controller.A, 1), wings);
end
command = zeros(1, wings);
flapAcceleration = zeros(1, wings);
perControl = round(1 / (parameters.output.rate_Hz * step));
perLog = round(1 / (500 * step));
count = round(options.duration_s / step);
logCount = floor(count / perLog) + 1;
[run.rootMoment, run.flap, run.flapRate, run.tipPlunge, ...
    run.tipTwist] = deal(zeros(logCount, wings));
run.time = (0:logCount - 1)' * perLog * step;
run.gust = zeros(logCount, wings);
run.modes = zeros(logCount, numel(index.q), wings);
logged = 0;
for k = 0:count
    gust = options.gust(k * step);
    if ~isempty(controller) && mod(k, perControl) == 0
        measured = plant.accelerometer.C * initial + plant.accelerometer.D * [flapAcceleration;
            gust] + options.noise * randn(2, wings);
        command = min(max(-controller.K * estimate, -actuator.maxAngle_rad), actuator.maxAngle_rad);
        estimate = controller.A * estimate + controller.B * command + ...
            controller.L * (measured - controller.C * estimate - controller.D * command);
    end
    if mod(k, perLog) == 0
        logged = logged + 1;
        run.rootMoment(logged, :) = plant.rootMoment * initial;
        run.flap(logged, :) = initial(index.flap, :);
        run.flapRate(logged, :) = initial(index.flapRate, :);
        tip = plant.tip * initial;
        run.tipPlunge(logged, :) = tip(1, :);
        run.tipTwist(logged, :) = tip(2, :);
        run.gust(logged, :) = gust;
        run.modes(logged, :, :) = reshape(initial(index.q, :), 1, numel(index.q), wings);
    end
    % The drive is the actuator; without play the flap is fixed to it.
    acceleration = actuator.bandwidth_radps^2 * (command - drive(1, :)) - ...
        2 * actuator.dampingRatio * actuator.bandwidth_radps * drive(2, :);
    before = drive(2, :);
    drive(2, :) = min(max(drive(2, :) + acceleration * step, -actuator.maxRate_radps), ...
        actuator.maxRate_radps);
    drive(1, :) = drive(1, :) + (before + drive(2, :)) / 2 * step;
    stopped = abs(drive(1, :)) >= actuator.maxAngle_rad;
    drive(1, stopped) = sign(drive(1, stopped)) * actuator.maxAngle_rad;
    drive(2, stopped & sign(drive(2, :)) == sign(drive(1, :))) = 0;
    if options.play_rad > 0
        play = min(max(play, drive(1, :) - options.play_rad / 2), ...
            drive(1, :) + options.play_rad / 2);
        hingeBandwidth = parameters.freeplay.hingeBandwidth_radps;
        flapAcceleration = hingeBandwidth^2 * (play - initial(index.flap, :)) - ...
            2 * hingeBandwidth * initial(index.flapRate, :);
    else
        flapAcceleration = (drive(2, :) - before) / step;
    end
    initial = Ad * initial + Bd * [flapAcceleration; gust];
end
run.finalState = initial;
end
