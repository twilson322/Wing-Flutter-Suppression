function study = freeplayStudy(parameters)
%FREEPLAYSTUDY Limit cycles from freeplay in the flap's drive, with the controller on. Each run
%   starts from a small twist and lasts parameters.freeplay.duration_s; the amplitude over the last
%   quarter is the limit cycle. It is compared with the describing-function prediction, which
%   replaces the play by the gain and phase it gives a sine wave and finds where the loop is
%   neutrally stable.
span = wing.span.structure(parameters);
freeplay = parameters.freeplay;
study.parameters = parameters;
designs = wing.span.designSchedule(parameters, span);
study.speeds = freeplay.speeds_mps;
for speedIndex = 1:numel(freeplay.speeds_mps)
    [study.amplitude_rad(speedIndex), study.frequency_radps(speedIndex), ...
        example] = cycle(parameters, span, designs, freeplay.speeds_mps(speedIndex), ...
        freeplay.play_rad);
    [study.predicted_rad(speedIndex), study.predictedFrequency_radps(speedIndex)] = ...
        describingFunction(parameters, span, designs, freeplay.speeds_mps(speedIndex), ...
        freeplay.play_rad);
    if freeplay.speeds_mps(speedIndex) == 150
        study.example = example;
    end
end
study.plays_rad = freeplay.playSweep_rad;
study.playSpeed_mps = 150;
for playIndex = 1:numel(freeplay.playSweep_rad)
    study.playAmplitude_rad(playIndex) = cycle(parameters, span, designs, study.playSpeed_mps, ...
        freeplay.playSweep_rad(playIndex));
    study.playPredicted_rad(playIndex) = describingFunction(parameters, span, designs, ...
        study.playSpeed_mps, freeplay.playSweep_rad(playIndex));
end
end

function [amplitude, frequency, example] = cycle(parameters, span, designs, speed, play)
plant = wing.span.wingModel(speed, parameters, span);
initial = zeros(size(plant.A, 1), 1);
initial(plant.index.qd(1)) = parameters.freeplay.kick;
options = struct('gust', @(time) 0, 'duration_s', parameters.freeplay.duration_s, 'wings', 1, ...
    'play_rad', play, 'noise', 0, 'initial', initial);
run = wing.span.simulate(plant, wing.span.scheduledController(designs, speed), parameters, options);
tail = run.time > 0.75 * parameters.freeplay.duration_s;
flap = run.flap(tail);
trend = polyfit(run.time(tail), flap, 2);
flap = flap - polyval(trend, run.time(tail));
amplitude = (max(flap) - min(flap)) / 2;
centered = flap - mean(flap);
upward = find(centered(1:end - 1) < 0 & centered(2:end) >= 0);
time = run.time(tail);
frequency = nan;
if numel(upward) > 2 && amplitude > 0.02 * play
    frequency = 2 * pi * (numel(upward) - 1) / (time(upward(end)) - time(upward(1)));
end
late = run.time > parameters.freeplay.duration_s - 1;
example = struct('time', run.time(late) - run.time(find(late, 1)), 'flap', run.flap(late), ...
    'tipTwist', run.tipTwist(late));
end

function [amplitude, frequency] = describingFunction(parameters, span, designs, speed, play)
% Backlash of width play on a sine of amplitude A at the drive: gain b1 + i*a1 with u = play / A.
plant = wing.span.wingModel(speed, parameters, span);
controller = wing.span.scheduledController(designs, speed);
half = play / 2;
amplitudes = half * logspace(log10(1.02), 2.5, 400);
radius = zeros(size(amplitudes));
for amplitudeIndex = 1:numel(amplitudes)
    ratio = half / amplitudes(amplitudeIndex);
    angle_ = asin(1 - 2 * ratio);
    inPhase = (pi / 2 + angle_ + (1 - 2 * ratio) * cos(angle_)) / pi;
    lagging = -4 * ratio * (1 - ratio) / pi;
    [~, ~, radius(amplitudeIndex)] = wing.span.closedLoop(plant, controller, parameters, ...
        inPhase + 1i * lagging);
end
% A stable limit cycle: smaller oscillations grow and larger ones decay.
crossing = find(radius(1:end - 1) >= 1 & radius(2:end) < 1, 1);
amplitude = 0;
frequency = nan;
if isempty(crossing)
    return
end
drive = amplitudes(crossing);
ratio = half / drive;
angle_ = asin(1 - 2 * ratio);
gain = (pi / 2 + angle_ + (1 - 2 * ratio) * cos(angle_)) / pi - 1i * 4 * ratio * (1 - ratio) / pi;
[A, ~] = wing.span.closedLoop(plant, controller, parameters, gain);
lambda = eig(A);
lambda = lambda(abs(angle(lambda)) > 1e-3);
[~, worst] = max(abs(lambda));
frequency = abs(angle(lambda(worst))) * parameters.output.rate_Hz;
amplitude = drive - half;
end
