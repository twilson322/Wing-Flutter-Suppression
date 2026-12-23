function study = gustStudy(parameters)
%GUSTSTUDY Peak root bending moment in the design gusts with and without control, below flutter, and
%   the largest gust the controlled wing recovers from past the uncontrolled flutter speed, where
%   the flap's rate and travel limits decide.
section = wing.span.structure(parameters);
study.parameters = parameters;
designs = wing.span.designSchedule(parameters, section);
speed = parameters.gust.speed_mps;
plant = wing.span.wingModel(speed, parameters, section);
[gust, wings, study.velocity_mps] = wing.span.gustSet(speed, parameters);
options = struct('gust', gust, 'duration_s', parameters.gust.duration_s, 'wings', wings, ...
    'play_rad', 0, 'noise', parameters.output.accelerometerNoise_mps2, 'initial', ...
    zeros(size(plant.A, 1), wings));
randn('state', 1); %#ok<RAND>
open = wing.span.simulate(plant, [], parameters, options);
closed = wing.span.simulate(plant, wing.span.scheduledController(designs, speed), parameters, ...
    options);
study.openPeak_Nm = max(abs(open.rootMoment));
study.closedPeak_Nm = max(abs(closed.rootMoment));
study.flapPeak_rad = max(abs(closed.flap));
study.flapRatePeak_radps = max(abs(closed.flapRate));
[~, worst] = max(study.openPeak_Nm);
study.example = struct('gradient_m', parameters.gust.gradients_m(worst), 'time', open.time, ...
    'gust', open.gust(:, worst), 'open', open.rootMoment(:, worst), 'closed', ...
    closed.rootMoment(:, worst), 'flap', closed.flap(:, worst));

% One gust at a few speeds, with the modes' motion, for the page's wing view.
study.view.nodeY = section.nodeY;
study.view.nodeShape = section.nodeShape;
study.view.speeds = [125, 150, 170];
study.view.gradient_m = 30;
for speedIndex = 1:numel(study.view.speeds)
    speed = study.view.speeds(speedIndex);
    plant = wing.span.wingModel(speed, parameters, section);
    gradient = study.view.gradient_m;
    peak = parameters.gust.referenceVelocity_mps * ...
        (gradient / parameters.gust.referenceGradient_m)^(1 / 6);
    % Small enough past the flutter speed for the flap's rate limit to stay out of the way.
    if speedIndex > 1
        peak = peak / 2;
    end
    options = struct('gust', @(time) peak / 2 * (1 - cos(pi * speed * time / gradient)) * ...
        (speed * time < 2 * gradient), 'duration_s', 2, 'wings', 1, 'play_rad', 0, 'noise', 0, ...
        'initial', zeros(size(plant.A, 1), 1));
    study.view.peak_mps(speedIndex) = peak;
    study.view.open{speedIndex} = wing.span.simulate(plant, [], parameters, options);
    study.view.closed{speedIndex} = wing.span.simulate(plant, ...
        wing.span.scheduledController(designs, speed), parameters, options);
end

study.speeds = 100:5:180;
scales = logspace(-2, 1, 61);
for speedIndex = 1:numel(study.speeds)
    speed = study.speeds(speedIndex);
    plant = wing.span.wingModel(speed, parameters, section);
    controller = wing.span.scheduledController(designs, speed);
    gradient = 30;
    design = parameters.gust.referenceVelocity_mps * ...
        (gradient / parameters.gust.referenceGradient_m)^(1 / 6);
    options = struct('gust', @(time) scales * design / 2 * ...
        (1 - cos(pi * speed * time / gradient)) * (speed * time < 2 * gradient), 'duration_s', ...
        parameters.gust.duration_s, 'wings', numel(scales), 'play_rad', 0, 'noise', 0, ...
        'initial', zeros(size(plant.A, 1), numel(scales)));
    run = wing.span.simulate(plant, controller, parameters, options);
    tail = run.time > parameters.gust.duration_s - 0.5;
    settled = max(abs(run.tipTwist(tail, :))) < parameters.sim.recoveredShare * ...
        max(abs(run.tipTwist)) & all(isfinite(run.tipTwist));
    failed = find(~settled, 1);
    study.recoverableGust_mps(speedIndex) = design * scales(end);
    if ~isempty(failed)
        study.recoverableGust_mps(speedIndex) = design * scales(max(failed - 1, 1)) * (failed > 1);
    end
end
study.recoverableGradient_m = gradient;
study.recoverableCap_mps = design * scales(end);
end
