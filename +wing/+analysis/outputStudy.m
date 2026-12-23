function study = outputStudy(parameters)
%OUTPUTSTUDY Flutter suppression from the two wingtip accelerometers: the speed range each
%   controller keeps stable, its loop margins with the loop broken at the flap command, and what
%   weighting the tip more heavily buys against gusts and costs in speed range.
span = wing.span.structure(parameters);
study.parameters = parameters;
designs = wing.span.designSchedule(parameters, span);
fixed = wing.span.outputDesign(parameters.output.fixedDesignSpeed_mps, parameters, span);
study.speeds = 40:1:260;
for speedIndex = 1:numel(study.speeds)
    plant = wing.span.wingModel(study.speeds(speedIndex), parameters, span);
    [~, ~, study.scheduledRadius(speedIndex)] = wing.span.closedLoop(plant, ...
        wing.span.scheduledController(designs, study.speeds(speedIndex)), parameters);
    [~, ~, study.fixedRadius(speedIndex)] = wing.span.closedLoop(plant, fixed, parameters);
end
study.scheduledTop = topSpeed(study.speeds, study.scheduledRadius);
study.fixedTop = topSpeed(study.speeds, study.fixedRadius);
study.marginSpeeds = parameters.output.designSpeeds_mps;
for marginSpeedIndex = 1:numel(study.marginSpeeds)
    plant = wing.span.wingModel(study.marginSpeeds(marginSpeedIndex), parameters, span);
    study.margins(marginSpeedIndex) = loopMargins(plant, ...
        wing.span.scheduledController(designs, study.marginSpeeds(marginSpeedIndex)), parameters);
end
study.tipReference_m = parameters.output.tipReferenceSweep_m;
for controller = 1:numel(study.tipReference_m)
    variant = parameters;
    variant.output.tipReference_m = study.tipReference_m(controller);
    trial = wing.span.designSchedule(variant, span);
    radius = arrayfun(@(speed) nthargout(3, @wing.span.closedLoop, ...
        wing.span.wingModel(speed, variant, span), wing.span.scheduledController(trial, speed), ...
        variant), study.speeds);
    study.sweepTop(controller) = topSpeed(study.speeds, radius);
    study.sweepMomentRatio(controller) = worstMomentRatio(variant, span, trial);
end
end

function speed = topSpeed(speeds, radius)
% Highest speed below which every speed from the slowest up is stable.
unstable = find(radius >= 1, 1);
speed = speeds(end);
if ~isempty(unstable)
    speed = speeds(max(unstable - 1, 1));
end
end

function ratio = worstMomentRatio(parameters, span, designs)
speed = parameters.gust.speed_mps;
plant = wing.span.wingModel(speed, parameters, span);
[gust, wings] = wing.span.gustSet(speed, parameters);
options = struct('gust', gust, 'duration_s', parameters.gust.duration_s, 'wings', wings, ...
    'play_rad', 0, 'noise', 0, 'initial', zeros(size(plant.A, 1), wings));
open = wing.span.simulate(plant, [], parameters, options);
closed = wing.span.simulate(plant, wing.span.scheduledController(designs, speed), parameters, ...
    options);
ratio = max(abs(closed.rootMoment(:))) / max(abs(open.rootMoment(:)));
end

function margins = loopMargins(plant, controller, parameters)
% How far the command that reaches the actuator can be scaled or delayed in phase, while the filter
% still sees the original command, before the loop goes unstable.
gains = logspace(-1.5, 1.5, 241);
stable = false(size(gains));
for gainIndex = 1:numel(gains)
    [~, stable(gainIndex)] = wing.span.closedLoop(plant, controller, parameters, gains(gainIndex));
end
middle = ceil(numel(gains) / 2);
low = find(~stable(1:middle), 1, 'last');
high = find(~stable(middle:end), 1);
margins.lowerGain = 0;
margins.upperGain = inf;
if ~isempty(low)
    margins.lowerGain = gains(low + 1);
end
if ~isempty(high)
    margins.upperGain = gains(middle + high - 2);
end
phases = (1:180) * pi / 180;
margins.phase_deg = 180;
for phaseIndex = 1:numel(phases)
    [~, lagging] = wing.span.closedLoop(plant, controller, parameters, ...
        exp(-1i * phases(phaseIndex)));
    if ~lagging
        margins.phase_deg = phaseIndex - 1;
        break
    end
end
end
