function study = gustStudy(p)
%GUSTSTUDY Peak root bending moment in the design gusts with and without control, below flutter, and the
%   largest gust the controlled wing recovers from past the uncontrolled flutter speed, where the flap's
%   rate and travel limits decide.
s = wing.span.structure(p);
study.parameters = p;
designs = wing.span.designSchedule(p, s);
U = p.gust.speed_mps;
plant = wing.span.wingModel(U, p, s);
[gust, wings, study.velocity_mps] = wing.span.gustSet(U, p);
options = struct('gust', gust, 'duration_s', p.gust.duration_s, 'wings', wings, 'play_rad', 0, 'noise', p.output.accelerometerNoise_mps2, 'initial', zeros(size(plant.A, 1), wings));
randn('state', 1); %#ok<RAND>
open = wing.span.simulate(plant, [], p, options);
closed = wing.span.simulate(plant, wing.span.scheduledController(designs, U), p, options);
study.openPeak_Nm = max(abs(open.rootMoment));
study.closedPeak_Nm = max(abs(closed.rootMoment));
study.flapPeak_rad = max(abs(closed.flap));
study.flapRatePeak_radps = max(abs(closed.flapRate));
[~, worst] = max(study.openPeak_Nm);
study.example = struct('gradient_m', p.gust.gradients_m(worst), 'time', open.time, 'gust', open.gust(:, worst), 'open', open.rootMoment(:, worst), 'closed', closed.rootMoment(:, worst), 'flap', closed.flap(:, worst));

% One gust at a few speeds, with the modes' motion, for the page's wing view.
study.view.nodeY = s.nodeY;
study.view.nodeShape = s.nodeShape;
study.view.speeds = [125, 150, 170];
study.view.gradient_m = 30;
for n = 1:numel(study.view.speeds)
    U = study.view.speeds(n);
    plant = wing.span.wingModel(U, p, s);
    H = study.view.gradient_m;
    peak = p.gust.referenceVelocity_mps * (H / p.gust.referenceGradient_m)^(1 / 6);
    % Small enough past the flutter speed for the flap's rate limit to stay out of the way.
    if n > 1
        peak = peak / 2;
    end
    options = struct('gust', @(time) peak / 2 * (1 - cos(pi * U * time / H)) * (U * time < 2 * H), 'duration_s', 2, 'wings', 1, 'play_rad', 0, 'noise', 0, 'initial', zeros(size(plant.A, 1), 1));
    study.view.peak_mps(n) = peak;
    study.view.open{n} = wing.span.simulate(plant, [], p, options);
    study.view.closed{n} = wing.span.simulate(plant, wing.span.scheduledController(designs, U), p, options);
end

study.speeds = 100:5:180;
scales = logspace(-2, 1, 61);
for n = 1:numel(study.speeds)
    U = study.speeds(n);
    plant = wing.span.wingModel(U, p, s);
    controller = wing.span.scheduledController(designs, U);
    H = 30;
    design = p.gust.referenceVelocity_mps * (H / p.gust.referenceGradient_m)^(1 / 6);
    options = struct('gust', @(time) scales * design / 2 * (1 - cos(pi * U * time / H)) * (U * time < 2 * H), 'duration_s', p.gust.duration_s, 'wings', numel(scales), 'play_rad', 0, 'noise', 0, 'initial', zeros(size(plant.A, 1), numel(scales)));
    run = wing.span.simulate(plant, controller, p, options);
    tail = run.time > p.gust.duration_s - 0.5;
    settled = max(abs(run.tipTwist(tail, :))) < p.sim.recoveredShare * max(abs(run.tipTwist)) & all(isfinite(run.tipTwist));
    failed = find(~settled, 1);
    study.recoverableGust_mps(n) = design * scales(end);
    if ~isempty(failed)
        study.recoverableGust_mps(n) = design * scales(max(failed - 1, 1)) * (failed > 1);
    end
end
study.recoverableGradient_m = H;
study.recoverableCap_mps = design * scales(end);
end
