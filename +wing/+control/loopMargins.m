function margins = loopMargins(model, gain)
%LOOPMARGINS Stability margins of u = -gain*x with the loop broken at the flap command, where the loop
%   transfer is L(s) = gain*(sI - A)^-1*B. The gain range is every factor on the loop gain that keeps
%   the closed loop stable, found from closed-loop eigenvalues, so it holds for an unstable plant. Phase
%   margin is the smallest at any frequency where |L| = 1, and the delay margin is that phase over its
%   crossover frequency.
stable = @(k) max(real(eig(model.A - k * model.B * gain))) < 0;
factors = logspace(-3, 3, 601);
ok = arrayfun(stable, factors);
if ~ok(factors == 1 | abs(factors - 1) == min(abs(factors - 1)))
    error('wing:unstableDesign', 'the closed loop is unstable at the design gain');
end
nominal = find(abs(factors - 1) == min(abs(factors - 1)), 1);
low = nominal;
while low > 1 && ok(low - 1)
    low = low - 1;
end
high = nominal;
while high < numel(factors) && ok(high + 1)
    high = high + 1;
end
margins.lowerGain = refine(stable, factors, low, -1);
margins.upperGain = refine(stable, factors, high, 1);
omega = logspace(-1, 4, 20000);
n = size(model.A, 1);
L = arrayfun(@(w) gain * ((1i * w * eye(n) - model.A) \ model.B), omega);
magnitude = abs(L);
crossings = find((magnitude(1:end - 1) - 1) .* (magnitude(2:end) - 1) < 0);
margins.phase_deg = inf;
margins.delay_s = inf;
margins.crossover_radps = nan;
for j = crossings
    phase = mod(angle(L(j)) * 180 / pi + 180, 360);
    phase = min(phase, 360 - phase);
    if phase < margins.phase_deg
        margins.phase_deg = phase;
        margins.crossover_radps = omega(j);
        margins.delay_s = phase * pi / 180 / omega(j);
    end
end
end

function factor = refine(stable, factors, index, direction)
if (direction < 0 && index == 1) || (direction > 0 && index == numel(factors))
    factor = factors(index);
    return
end
inside = factors(index);
outside = factors(index + direction);
for n = 1:40
    middle = sqrt(inside * outside);
    if stable(middle)
        inside = middle;
    else
        outside = middle;
    end
end
factor = inside;
end
