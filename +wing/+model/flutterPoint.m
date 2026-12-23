function [speed, frequency, sweep] = flutterPoint(p, modelAt)
%FLUTTERPOINT Lowest airspeed where an eigenvalue of modelAt(speed).A crosses into the right half-plane,
%   refined by bisection, with the frequency (rad/s) of that eigenvalue there. modelAt defaults to the
%   open-loop section. sweep holds the largest real part at every speed in p.sweep.speeds_mps.
if nargin < 2
    modelAt = @(U) wing.model.sectionModel(U, p);
end
speeds = p.sweep.speeds_mps;
growth = arrayfun(@(U) max(real(eig(modelAt(U).A))), speeds);
sweep = struct('speeds', speeds, 'growth', growth);
first = find(growth(1:end - 1) < 0 & growth(2:end) >= 0, 1);
speed = nan;
frequency = nan;
if isempty(first)
    return
end
low = speeds(first);
high = speeds(first + 1);
while high - low > p.sweep.tolerance_mps
    middle = (low + high) / 2;
    if max(real(eig(modelAt(middle).A))) < 0
        low = middle;
    else
        high = middle;
    end
end
speed = (low + high) / 2;
lambda = eig(modelAt(speed).A);
[~, k] = max(real(lambda));
frequency = abs(imag(lambda(k)));
end
