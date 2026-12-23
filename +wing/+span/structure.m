function s = structure(p)
%STRUCTURE Finite-element model of the cantilever wing in bending and torsion, and its natural modes.
%   Each node has a plunge (positive down), its slope and a twist (nose up). Bending uses cubic Hermite
%   elements and twist linear ones. Integrals over the span use four Gauss points per element.
%   s.modes holds mass-normalized modes as columns, s.shape the plunge and twist of each mode at the
%   Gauss points (2 x modes x points), s.weight the points' span lengths, s.y their positions, and
%   s.tipShape the plunge and twist of each mode at the tip.
%   s.rootCurvature gives the curvature at the root, for the root bending moment.
c = p.span;
section = p.section;
count = c.elements;
L = c.length_m / count;
[point, weight] = deal([-1, 1, -1, 1] .* sqrt(3 / 7 + [-2, -2, 2, 2] / 7 * sqrt(6 / 5)), [18 + sqrt(30), 18 + sqrt(30), 18 - sqrt(30), 18 - sqrt(30)] / 36);
offset = section.semichord_m * section.cgOffset;
massMatrix = section.mass_kgpm * [1, offset; offset, section.inertiaAboutElasticAxis_kgm / section.mass_kgpm];
dofs = 3 * (count + 1);
M = zeros(dofs);
K = zeros(dofs);
points = numel(point) * count;
rows = zeros(2, dofs, points);
s.weight = zeros(points, 1);
s.y = zeros(points, 1);
n = 0;
for e = 1:count
    own = 3 * (e - 1) + (1:6);
    for g = 1:numel(point)
        x = (point(g) + 1) / 2;
        w = weight(g) * L / 2;
        plunge = [1 - 3 * x^2 + 2 * x^3, L * (x - 2 * x^2 + x^3), 0, 3 * x^2 - 2 * x^3, L * (x^3 - x^2), 0];
        twist = [0, 0, 1 - x, 0, 0, x];
        curvature = [-6 + 12 * x, L * (-4 + 6 * x), 0, 6 - 12 * x, L * (6 * x - 2), 0] / L^2;
        twistRate = [0, 0, -1, 0, 0, 1] / L;
        N = [plunge; twist];
        M(own, own) = M(own, own) + w * (N' * massMatrix * N);
        K(own, own) = K(own, own) + w * (c.bendingStiffness_Nm2 * (curvature' * curvature) + c.torsionStiffness_Nm2 * (twistRate' * twistRate));
        n = n + 1;
        rows(:, own, n) = N;
        s.weight(n) = w;
        s.y(n) = (e - 1 + x) * L;
    end
end
free = 4:dofs;
[vectors, values] = eig((K(free, free) + K(free, free)') / 2, (M(free, free) + M(free, free)') / 2);
[values, order] = sort(real(diag(values)));
modeCount = min(c.modes, numel(free));
vectors = real(vectors(:, order(1:modeCount)));
vectors = vectors ./ sqrt(sum(vectors .* (M(free, free) * vectors), 1));
s.frequency_radps = sqrt(values(1:modeCount));
s.modes = [zeros(3, modeCount); vectors];
s.shape = zeros(2, modeCount, points);
for n = 1:points
    s.shape(:, :, n) = rows(:, :, n) * s.modes;
end
s.tipShape = s.modes([dofs - 2, dofs], :);
rootCurvature = zeros(1, dofs);
rootCurvature(1:6) = [-6, -4 * L, 0, 6, -2 * L, 0] / L^2;
s.rootCurvature = rootCurvature * s.modes;
s.nodeY = (0:count)' * L;
s.nodeShape = permute(reshape(s.modes, 3, count + 1, modeCount), [2, 1, 3]);
end
