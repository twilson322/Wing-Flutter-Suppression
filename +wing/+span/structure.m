function wingStructure = structure(parameters)
%STRUCTURE Finite-element model of the cantilever wing in bending and torsion, and its natural
%   modes. Each node has a plunge (positive down), its slope and a twist (nose up). Bending uses
%   cubic Hermite elements and twist linear ones. Integrals over the span use four Gauss points per
%   element. wingStructure.modes holds mass-normalized modes as columns, wingStructure.shape the
%   plunge and twist of each mode at the Gauss points (2 x modes x points), wingStructure.weight the
%   points' span lengths, wingStructure.y their positions, and wingStructure.tipShape the plunge and
%   twist of each mode at the tip. wingStructure.rootCurvature gives the curvature at the root, for
%   the root bending moment.
span = parameters.span;
section = parameters.section;
count = span.elements;
L = span.length_m / count;
[point, weight] = deal([-1, 1, -1, 1] .* sqrt(3 / 7 + [-2, -2, 2, 2] / 7 * sqrt(6 / 5)), ...
    [18 + sqrt(30), 18 + sqrt(30), 18 - sqrt(30), 18 - sqrt(30)] / 36);
offset = section.semichord_m * section.cgOffset;
massMatrix = section.mass_kgpm * [1, offset;
    offset, section.inertiaAboutElasticAxis_kgm / section.mass_kgpm];
dofs = 3 * (count + 1);
M = zeros(dofs);
K = zeros(dofs);
points = numel(point) * count;
rows = zeros(2, dofs, points);
wingStructure.weight = zeros(points, 1);
wingStructure.y = zeros(points, 1);
spanPoint = 0;
for element = 1:count
    own = 3 * (element - 1) + (1:6);
    for pointIndex = 1:numel(point)
        position = (point(pointIndex) + 1) / 2;
        pointWeight = weight(pointIndex) * L / 2;
        plunge = [1 - 3 * position^2 + 2 * position^3, ...
            L * (position - 2 * position^2 + position^3), 0, 3 * position^2 - 2 * position^3, ...
            L * (position^3 - position^2), 0];
        twist = [0, 0, 1 - position, 0, 0, position];
        curvature = [-6 + 12 * position, L * (-4 + 6 * position), 0, 6 - 12 * position, ...
            L * (6 * position - 2), 0] / L^2;
        twistRate = [0, 0, -1, 0, 0, 1] / L;
        N = [plunge; twist];
        M(own, own) = M(own, own) + pointWeight * (N' * massMatrix * N);
        K(own, own) = K(own, own) + pointWeight * ...
            (span.bendingStiffness_Nm2 * (curvature' * curvature) + ...
            span.torsionStiffness_Nm2 * (twistRate' * twistRate));
        spanPoint = spanPoint + 1;
        rows(:, own, spanPoint) = N;
        wingStructure.weight(spanPoint) = pointWeight;
        wingStructure.y(spanPoint) = (element - 1 + position) * L;
    end
end
free = 4:dofs;
[vectors, values] = eig((K(free, free) + K(free, free)') / 2, (M(free, free) + M(free, free)') / 2);
[values, order] = sort(real(diag(values)));
modeCount = min(span.modes, numel(free));
vectors = real(vectors(:, order(1:modeCount)));
vectors = vectors ./ sqrt(sum(vectors .* (M(free, free) * vectors), 1));
wingStructure.frequency_radps = sqrt(values(1:modeCount));
wingStructure.modes = [zeros(3, modeCount); vectors];
wingStructure.shape = zeros(2, modeCount, points);
for spanPoint = 1:points
    wingStructure.shape(:, :, spanPoint) = rows(:, :, spanPoint) * wingStructure.modes;
end
wingStructure.tipShape = wingStructure.modes([dofs - 2, dofs], :);
rootCurvature = zeros(1, dofs);
rootCurvature(1:6) = [-6, -4 * L, 0, 6, -2 * L, 0] / L^2;
wingStructure.rootCurvature = rootCurvature * wingStructure.modes;
wingStructure.nodeY = (0:count)' * L;
wingStructure.nodeShape = permute(reshape(wingStructure.modes, 3, count + 1, modeCount), [2, 1, 3]);
end
