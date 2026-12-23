function [gust, count, velocity] = gustSet(speed, p)
%GUSTSET The design one-minus-cosine gusts met at speed (m/s), one per gradient distance in
%   p.gust.gradients_m, as a function of time that returns a row of upward gust speeds.
H = p.gust.gradients_m;
velocity = p.gust.referenceVelocity_mps * (H / p.gust.referenceGradient_m).^(1 / 6);
gust = @(time) velocity / 2 .* (1 - cos(pi * speed * time ./ H)) .* (speed * time < 2 * H);
count = numel(H);
end
