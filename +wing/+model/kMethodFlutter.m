function [speed, frequency] = kMethodFlutter(p, form)
%KMETHODFLUTTER Flutter speed and frequency of the section by the k method: for each reduced frequency k
%   the harmonic aeroelastic equations become an eigenvalue problem for the frequency and the structural
%   damping g needed for neutral oscillation, and flutter is where g crosses zero. This is independent of
%   the state-space assembly in sectionModel and uses C(k) of the given form ('exact' or 'jones').
reference = wing.model.sectionModel(1, p);
b = p.section.semichord_m;
t = reference.terms;
Ms = reference.structure.mass;
Ks = reference.structure.stiffness;
% Terms proportional to U in sectionModel at U = 1.
Cnc1 = t.Cnc;
Fc1 = t.Fc;
Qq1 = t.Qq;
ks = logspace(-2.5, 0.5, 3000);
g = zeros(2, numel(ks));
w = zeros(2, numel(ks));
for n = 1:numel(ks)
    k = ks(n);
    C = wing.model.theodorsenFunction(k, form, p);
    aero = t.Mnc - 1i * (b / k) * Cnc1 + (b / k) * C * Fc1 * ((b / k) * Qq1 + 1i * t.Qqd);
    % Ks*(1 + i*g)*q = omega^2*(Ms + aero)*q, so each eigenvalue of (Ms + aero) \ Ks is
    % omega^2 / (1 + i*g).
    inverse = 1 ./ eig((Ms + aero) \ Ks);
    frequencies = 1 ./ sqrt(real(inverse));
    [frequencies, order] = sort(frequencies);
    w(:, n) = frequencies;
    g(:, n) = imag(inverse(order)) ./ real(inverse(order));
end
speed = inf;
frequency = nan;
for branch = 1:2
    cross = find(g(branch, 1:end - 1) .* g(branch, 2:end) < 0);
    for j = cross
        fraction = g(branch, j) / (g(branch, j) - g(branch, j + 1));
        omega = w(branch, j) + fraction * (w(branch, j + 1) - w(branch, j));
        kc = ks(j) + fraction * (ks(j + 1) - ks(j));
        U = omega * b / kc;
        if U < speed
            speed = U;
            frequency = omega;
        end
    end
end
end
