function study = freeplayStudy(p)
%FREEPLAYSTUDY Limit cycles from freeplay in the flap's drive, with the controller on.
%   Each run starts from a small twist and lasts p.freeplay.duration_s; the amplitude over the last
%   quarter is the limit cycle. It is compared with the describing-function prediction, which replaces
%   the play by the gain and phase it gives a sine wave and finds where the loop is neutrally stable.
s = wing.span.structure(p);
f = p.freeplay;
study.parameters = p;
designs = wing.span.designSchedule(p, s);
study.speeds = f.speeds_mps;
for n = 1:numel(f.speeds_mps)
    [study.amplitude_rad(n), study.frequency_radps(n), example] = cycle(p, s, designs, f.speeds_mps(n), f.play_rad);
    [study.predicted_rad(n), study.predictedFrequency_radps(n)] = describingFunction(p, s, designs, f.speeds_mps(n), f.play_rad);
    if f.speeds_mps(n) == 150
        study.example = example;
    end
end
study.plays_rad = f.playSweep_rad;
study.playSpeed_mps = 150;
for n = 1:numel(f.playSweep_rad)
    study.playAmplitude_rad(n) = cycle(p, s, designs, study.playSpeed_mps, f.playSweep_rad(n));
    study.playPredicted_rad(n) = describingFunction(p, s, designs, study.playSpeed_mps, f.playSweep_rad(n));
end
end

function [amplitude, frequency, example] = cycle(p, s, designs, U, play)
plant = wing.span.wingModel(U, p, s);
initial = zeros(size(plant.A, 1), 1);
initial(plant.index.qd(1)) = p.freeplay.kick;
options = struct('gust', @(time) 0, 'duration_s', p.freeplay.duration_s, 'wings', 1, 'play_rad', play, 'noise', 0, 'initial', initial);
run = wing.span.simulate(plant, wing.span.scheduledController(designs, U), p, options);
tail = run.time > 0.75 * p.freeplay.duration_s;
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
late = run.time > p.freeplay.duration_s - 1;
example = struct('time', run.time(late) - run.time(find(late, 1)), 'flap', run.flap(late), 'tipTwist', run.tipTwist(late));
end

function [amplitude, frequency] = describingFunction(p, s, designs, U, play)
% Backlash of width play on a sine of amplitude A at the drive: gain b1 + i*a1 with u = play / A.
plant = wing.span.wingModel(U, p, s);
controller = wing.span.scheduledController(designs, U);
half = play / 2;
amplitudes = half * logspace(log10(1.02), 2.5, 400);
radius = zeros(size(amplitudes));
for n = 1:numel(amplitudes)
    r = half / amplitudes(n);
    angle_ = asin(1 - 2 * r);
    inPhase = (pi / 2 + angle_ + (1 - 2 * r) * cos(angle_)) / pi;
    lagging = -4 * r * (1 - r) / pi;
    [~, ~, radius(n)] = wing.span.closedLoop(plant, controller, p, inPhase + 1i * lagging);
end
% A stable limit cycle: smaller oscillations grow and larger ones decay.
crossing = find(radius(1:end - 1) >= 1 & radius(2:end) < 1, 1);
amplitude = 0;
frequency = nan;
if isempty(crossing)
    return
end
drive = amplitudes(crossing);
r = half / drive;
angle_ = asin(1 - 2 * r);
gain = (pi / 2 + angle_ + (1 - 2 * r) * cos(angle_)) / pi - 1i * 4 * r * (1 - r) / pi;
[A, ~] = wing.span.closedLoop(plant, controller, p, gain);
lambda = eig(A);
lambda = lambda(abs(angle(lambda)) > 1e-3);
[~, worst] = max(abs(lambda));
frequency = abs(angle(lambda(worst))) * p.output.rate_Hz;
amplitude = drive - half;
end
