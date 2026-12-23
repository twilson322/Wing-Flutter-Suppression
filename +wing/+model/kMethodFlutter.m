function [speed, frequency] = kMethodFlutter(parameters, form)
%KMETHODFLUTTER Flutter speed and frequency of the section by the k method: for each reduced
%   frequency k the harmonic aeroelastic equations become an eigenvalue problem for the frequency
%   and the structural damping g needed for neutral oscillation, and flutter is where g crosses
%   zero. This is independent of the state-space assembly in sectionModel and uses C(k) of the given
%   form ('exact' or 'jones').
reference = wing.model.sectionModel(1, parameters);
semichord = parameters.section.semichord_m;
terms = reference.terms;
mass = reference.structure.mass;
stiffness = reference.structure.stiffness;
% Terms proportional to U in sectionModel at U = 1.
Cnc1 = terms.Cnc;
Fc1 = terms.Fc;
Qq1 = terms.Qq;
reducedFrequencies = logspace(-2.5, 0.5, 3000);
damping = zeros(2, numel(reducedFrequencies));
omega_radps = zeros(2, numel(reducedFrequencies));
for frequencyIndex = 1:numel(reducedFrequencies)
    reducedFrequency = reducedFrequencies(frequencyIndex);
    C = wing.model.theodorsenFunction(reducedFrequency, form, parameters);
    aero = terms.Mnc - 1i * (semichord / reducedFrequency) * Cnc1 + ...
        (semichord / reducedFrequency) * C * Fc1 * ...
        ((semichord / reducedFrequency) * Qq1 + 1i * terms.Qqd);
    % stiffness*(1 + i*g)*q = omega^2*(mass + aero)*q, so each eigenvalue of (mass + aero) \
    % stiffness is omega^2 / (1 + i*g).
    inverse = 1 ./ eig((mass + aero) \ stiffness);
    frequencies = 1 ./ sqrt(real(inverse));
    [frequencies, order] = sort(frequencies);
    omega_radps(:, frequencyIndex) = frequencies;
    damping(:, frequencyIndex) = imag(inverse(order)) ./ real(inverse(order));
end
speed = inf;
frequency = nan;
for branch = 1:2
    cross = find(damping(branch, 1:end - 1) .* damping(branch, 2:end) < 0);
    for crossing = cross
        fraction = damping(branch, crossing) / ...
            (damping(branch, crossing) - damping(branch, crossing + 1));
        omega = omega_radps(branch, crossing) + ...
            fraction * (omega_radps(branch, crossing + 1) - omega_radps(branch, crossing));
        crossingFrequency = reducedFrequencies(crossing) + ...
            fraction * (reducedFrequencies(crossing + 1) - reducedFrequencies(crossing));
        airspeed = omega * semichord / crossingFrequency;
        if airspeed < speed
            speed = airspeed;
            frequency = omega;
        end
    end
end
end
