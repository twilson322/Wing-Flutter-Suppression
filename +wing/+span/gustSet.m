function [gust, count, velocity] = gustSet(speed, parameters)
%GUSTSET The design one-minus-cosine gusts met at speed (m/s), one per gradient distance in
%   parameters.gust.gradients_m, as a function of time that returns a row of upward gust speeds.
gradients = parameters.gust.gradients_m;
velocity = parameters.gust.referenceVelocity_mps * ...
    (gradients / parameters.gust.referenceGradient_m).^(1 / 6);
gust = @(time) velocity / 2 .* (1 - cos(pi * speed * time ./ gradients)) .* ...
    (speed * time < 2 * gradients);
count = numel(gradients);
end
