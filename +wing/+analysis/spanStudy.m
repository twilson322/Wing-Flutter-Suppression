function study = spanStudy(parameters)
%SPANSTUDY The whole wing without control: flutter point against the published one, its convergence
%   with the number of elements and modes, and frequency and damping of the two lowest modes against
%   airspeed.
study.parameters = parameters;
span = wing.span.structure(parameters);
study.frequency_radps = span.frequency_radps;
undamped = parameters;
undamped.span.dampingRatio = 0;
[study.flutterSpeed, study.flutterFrequency] = flutter(parameters);
[study.undampedSpeed, study.undampedFrequency] = flutter(undamped);
for elementIndex = 1:numel(parameters.span.elementSweep)
    variant = undamped;
    variant.span.elements = parameters.span.elementSweep(elementIndex);
    study.speedByElements(elementIndex) = flutter(variant);
end
for modeIndex = 1:numel(parameters.span.modeSweep)
    variant = undamped;
    variant.span.modes = parameters.span.modeSweep(modeIndex);
    study.speedByModes(modeIndex) = flutter(variant);
end
study.speeds = 20:2:200;
study.modeFrequency = nan(numel(study.speeds), 2);
study.modeDamping = nan(numel(study.speeds), 2);
previous = 1i * span.frequency_radps(1:2);
for speedIndex = 1:numel(study.speeds)
    model = wing.span.wingModel(study.speeds(speedIndex), parameters, span);
    lambda = eig(model.A);
    lambda = lambda(imag(lambda) > 1);
    for caseIndex = 1:2
        [~, nearest] = min(abs(lambda - previous(caseIndex)));
        previous(caseIndex) = lambda(nearest);
        study.modeFrequency(speedIndex, caseIndex) = abs(previous(caseIndex));
        study.modeDamping(speedIndex, caseIndex) = -real(previous(caseIndex)) / ...
            abs(previous(caseIndex));
    end
end
study.nodeY = span.nodeY;
study.nodeShape = span.nodeShape(:, :, 1:3);
end

function [speed, frequency] = flutter(parameters)
span = wing.span.structure(parameters);
[speed, frequency] = wing.model.flutterPoint(parameters, ...
    @(airspeed) uncontrolled(airspeed, parameters, span));
end

function model = uncontrolled(speed, parameters, span)
% The flap and gust states do not feel the wing, and the still flap's double integrator is left out.
full = wing.span.wingModel(speed, parameters, span);
model.A = full.A(1:full.index.flap - 1, 1:full.index.flap - 1);
end
