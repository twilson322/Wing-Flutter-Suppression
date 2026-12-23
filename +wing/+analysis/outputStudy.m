function study = outputStudy(p)
%OUTPUTSTUDY Flutter suppression from the two wingtip accelerometers: the speed range each controller
%   keeps stable, its loop margins with the loop broken at the flap command, and what weighting the tip
%   more heavily buys against gusts and costs in speed range.
s = wing.span.structure(p);
study.parameters = p;
designs = wing.span.designSchedule(p, s);
fixed = wing.span.outputDesign(p.output.fixedDesignSpeed_mps, p, s);
study.speeds = 40:1:260;
for n = 1:numel(study.speeds)
    plant = wing.span.wingModel(study.speeds(n), p, s);
    [~, ~, study.scheduledRadius(n)] = wing.span.closedLoop(plant, wing.span.scheduledController(designs, study.speeds(n)), p);
    [~, ~, study.fixedRadius(n)] = wing.span.closedLoop(plant, fixed, p);
end
study.scheduledTop = topSpeed(study.speeds, study.scheduledRadius);
study.fixedTop = topSpeed(study.speeds, study.fixedRadius);
study.marginSpeeds = p.output.designSpeeds_mps;
for n = 1:numel(study.marginSpeeds)
    plant = wing.span.wingModel(study.marginSpeeds(n), p, s);
    study.margins(n) = loopMargins(plant, wing.span.scheduledController(designs, study.marginSpeeds(n)), p);
end
study.tipReference_m = p.output.tipReferenceSweep_m;
for k = 1:numel(study.tipReference_m)
    q = p;
    q.output.tipReference_m = study.tipReference_m(k);
    trial = wing.span.designSchedule(q, s);
    radius = arrayfun(@(U) nthargout(3, @wing.span.closedLoop, wing.span.wingModel(U, q, s), wing.span.scheduledController(trial, U), q), study.speeds);
    study.sweepTop(k) = topSpeed(study.speeds, radius);
    study.sweepMomentRatio(k) = worstMomentRatio(q, s, trial);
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

function ratio = worstMomentRatio(p, s, designs)
U = p.gust.speed_mps;
plant = wing.span.wingModel(U, p, s);
[gust, wings] = wing.span.gustSet(U, p);
options = struct('gust', gust, 'duration_s', p.gust.duration_s, 'wings', wings, 'play_rad', 0, 'noise', 0, 'initial', zeros(size(plant.A, 1), wings));
open = wing.span.simulate(plant, [], p, options);
closed = wing.span.simulate(plant, wing.span.scheduledController(designs, U), p, options);
ratio = max(abs(closed.rootMoment(:))) / max(abs(open.rootMoment(:)));
end

function m = loopMargins(plant, k, p)
% How far the command that reaches the actuator can be scaled or delayed in phase, while the filter still
% sees the original command, before the loop goes unstable.
gains = logspace(-1.5, 1.5, 241);
stable = false(size(gains));
for n = 1:numel(gains)
    [~, stable(n)] = wing.span.closedLoop(plant, k, p, gains(n));
end
middle = ceil(numel(gains) / 2);
low = find(~stable(1:middle), 1, 'last');
high = find(~stable(middle:end), 1);
m.lowerGain = 0;
m.upperGain = inf;
if ~isempty(low)
    m.lowerGain = gains(low + 1);
end
if ~isempty(high)
    m.upperGain = gains(middle + high - 2);
end
phases = (1:180) * pi / 180;
m.phase_deg = 180;
for n = 1:numel(phases)
    [~, lagging] = wing.span.closedLoop(plant, k, p, exp(-1i * phases(n)));
    if ~lagging
        m.phase_deg = n - 1;
        break
    end
end
end
