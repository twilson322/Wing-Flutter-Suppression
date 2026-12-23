function [A, stable, radius] = closedLoop(plant, controller, p, scale)
%CLOSEDLOOP The wing with its linear actuator and sampled controller, over one controller sample.
%   radius is the largest eigenvalue magnitude, below 1 when stable. scale (optional, may be complex)
%   multiplies the command on its way to the actuator, for loop margins.
if nargin < 4
    scale = 1;
end
a = p.actuator;
i = plant.index;
n = size(plant.A, 1);
row = zeros(1, n);
row([i.flap, i.flapRate]) = [-a.bandwidth_radps^2, -2 * a.dampingRatio * a.bandwidth_radps];
Ac = plant.A + plant.B(:, 1) * row;
Bc = plant.B(:, 1) * a.bandwidth_radps^2;
block = expm([Ac, Bc; zeros(1, n + 1)] / p.output.rate_Hz);
C = plant.accelerometer.C + plant.accelerometer.D(:, 1) * row;
D = plant.accelerometer.D(:, 1) * a.bandwidth_radps^2;
k = controller;
A = [block(1:n, 1:n), -scale * block(1:n, n + 1) * k.K; k.L * C, k.A - k.B * k.K - k.L * (k.C - k.D * k.K) - scale * k.L * D * k.K];
radius = max(abs(eig(A)));
stable = radius < 1;
end
