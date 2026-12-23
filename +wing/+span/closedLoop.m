function [A, stable, radius] = closedLoop(plant, controller, parameters, scale)
%CLOSEDLOOP The wing with its linear actuator and sampled controller, over one controller sample.
%   radius is the largest eigenvalue magnitude, below 1 when stable. scale (optional, may be
%   complex) multiplies the command on its way to the actuator, for loop margins.
if nargin < 4
    scale = 1;
end
actuator = parameters.actuator;
index = plant.index;
n = size(plant.A, 1);
row = zeros(1, n);
row([index.flap, index.flapRate]) = [-actuator.bandwidth_radps^2, ...
    -2 * actuator.dampingRatio * actuator.bandwidth_radps];
Ac = plant.A + plant.B(:, 1) * row;
Bc = plant.B(:, 1) * actuator.bandwidth_radps^2;
block = expm([Ac, Bc; zeros(1, n + 1)] / parameters.output.rate_Hz);
C = plant.accelerometer.C + plant.accelerometer.D(:, 1) * row;
D = plant.accelerometer.D(:, 1) * actuator.bandwidth_radps^2;
gains = controller;
A = [block(1:n, 1:n), -scale * block(1:n, n + 1) * gains.K;
    gains.L * C, gains.A - gains.B * gains.K - gains.L * (gains.C - gains.D * gains.K) - ...
        scale * gains.L * D * gains.K];
radius = max(abs(eig(A)));
stable = radius < 1;
end
