function study = spanStudy(p)
%SPANSTUDY The whole wing without control: flutter point against the published one, its convergence with
%   the number of elements and modes, and frequency and damping of the two lowest modes against airspeed.
study.parameters = p;
s = wing.span.structure(p);
study.frequency_radps = s.frequency_radps;
undamped = p;
undamped.span.dampingRatio = 0;
[study.flutterSpeed, study.flutterFrequency] = flutter(p);
[study.undampedSpeed, study.undampedFrequency] = flutter(undamped);
for k = 1:numel(p.span.elementSweep)
    q = undamped;
    q.span.elements = p.span.elementSweep(k);
    study.speedByElements(k) = flutter(q);
end
for k = 1:numel(p.span.modeSweep)
    q = undamped;
    q.span.modes = p.span.modeSweep(k);
    study.speedByModes(k) = flutter(q);
end
study.speeds = 20:2:200;
study.modeFrequency = nan(numel(study.speeds), 2);
study.modeDamping = nan(numel(study.speeds), 2);
previous = 1i * s.frequency_radps(1:2);
for n = 1:numel(study.speeds)
    model = wing.span.wingModel(study.speeds(n), p, s);
    lambda = eig(model.A);
    lambda = lambda(imag(lambda) > 1);
    for m = 1:2
        [~, nearest] = min(abs(lambda - previous(m)));
        previous(m) = lambda(nearest);
        study.modeFrequency(n, m) = abs(previous(m));
        study.modeDamping(n, m) = -real(previous(m)) / abs(previous(m));
    end
end
study.nodeY = s.nodeY;
study.nodeShape = s.nodeShape(:, :, 1:3);
end

function [speed, frequency] = flutter(p)
s = wing.span.structure(p);
[speed, frequency] = wing.model.flutterPoint(p, @(U) uncontrolled(U, p, s));
end

function model = uncontrolled(U, p, s)
% The flap and gust states do not feel the wing, and the still flap's double integrator is left out.
full = wing.span.wingModel(U, p, s);
model.A = full.A(1:full.index.flap - 1, 1:full.index.flap - 1);
end
