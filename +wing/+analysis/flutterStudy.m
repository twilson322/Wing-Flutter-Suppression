function study = flutterStudy(parameters)
%FLUTTERSTUDY The open-loop section: the benchmark check, frequency and damping of its two
%   aeroelastic modes against airspeed, its flutter point by the state-space model and by the k
%   method with Jones' and with the exact Theodorsen function, its static divergence speed, and the
%   flap reversal speed, where a steady flap deflection stops changing the section's lift because of
%   the twist it causes.
study.parameters = parameters;
benchmark = wing.model.benchmarkSection(parameters);
benchmark.sweep.speeds_mps = 1:0.05:12;
[study.benchmark.speed, study.benchmark.frequency] = wing.model.flutterPoint(benchmark);
[study.benchmark.kJones, ~] = wing.model.kMethodFlutter(benchmark, 'jones');
[study.benchmark.kExact, ~] = wing.model.kMethodFlutter(benchmark, 'exact');
study.benchmark.published = parameters.benchmark.publishedFlutterSpeed;

[study.flutterSpeed, study.flutterFrequency] = wing.model.flutterPoint(parameters);
[study.kJonesSpeed, study.kJonesFrequency] = wing.model.kMethodFlutter(parameters, 'jones');
[study.kExactSpeed, study.kExactFrequency] = wing.model.kMethodFlutter(parameters, 'exact');

speeds = 20:1:300;
study.speeds = speeds;
study.frequency = nan(numel(speeds), 2);
study.damping = nan(numel(speeds), 2);
study.growth = zeros(numel(speeds), 1);
study.staticGrowth = -inf(numel(speeds), 1);
study.flapLift = zeros(numel(speeds), 1);
previous = [];
for speedIndex = 1:numel(speeds)
    model = wing.model.sectionModel(speeds(speedIndex), parameters);
    lambda = eig(model.A(1:6, 1:6));
    study.growth(speedIndex) = max(real(lambda));
    real_ = lambda(abs(imag(lambda)) < 1e-9);
    if ~isempty(real_)
        study.staticGrowth(speedIndex) = max(real(real_));
    end
    modes = lambda(imag(lambda) > 1e-9);
    if numel(modes) == 2
        if isempty(previous)
            [~, order] = sort(abs(modes));
        else
            % Continue each mode from the nearest eigenvalue at the previous speed.
            if abs(modes(1) - previous(1)) + abs(modes(2) - previous(2)) <= ...
                abs(modes(2) - previous(1)) + abs(modes(1) - previous(2))
                order = [1; 2];
            else
                order = [2; 1];
            end
        end
        modes = modes(order);
        previous = modes;
        study.frequency(speedIndex, :) = abs(modes).';
        study.damping(speedIndex, :) = (-real(modes) ./ abs(modes)).';
    end
    % Steady lift per unit flap deflection: the plunge spring carries the lift, so lift = kh * h.
    steady = -model.A \ model.B;
    study.flapLift(speedIndex) = -model.structure.stiffness(1, 1) * steady(1);
end
study.divergenceSpeed = crossing(speeds, study.staticGrowth);
study.reversalSpeed = crossing(speeds, -study.flapLift);
end

function speed = crossing(speeds, values)
index = find(values(1:end - 1) < 0 & values(2:end) >= 0, 1);
speed = nan;
if ~isempty(index)
    speed = speeds(index) - values(index) * (speeds(index + 1) - speeds(index)) / ...
        (values(index + 1) - values(index));
end
end
