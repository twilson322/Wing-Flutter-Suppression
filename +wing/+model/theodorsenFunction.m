function C = theodorsenFunction(reducedFrequency, form, parameters)
%THEODORSENFUNCTION Theodorsen's lift deficiency function C(k) at reduced frequency k = omega * b /
%   U. form 'exact' uses Hankel functions, C = hankel1(k) / (hankel1(k) + i*hankel0(k)) with H the
%   Hankel functions of the second kind. form 'jones' is the frequency response of the Wagner
%   approximation in parameters.aero.
if strcmp(form, 'exact')
    hankel0 = besselj(0, reducedFrequency) - 1i * bessely(0, reducedFrequency);
    hankel1 = besselj(1, reducedFrequency) - 1i * bessely(1, reducedFrequency);
    C = hankel1 ./ (hankel1 + 1i * hankel0);
else
    C = ones(size(reducedFrequency));
    for wagnerGainIndex = 1:numel(parameters.aero.wagnerGain)
        C = C - parameters.aero.wagnerGain(wagnerGainIndex) * 1i * reducedFrequency ./ ...
            (1i * reducedFrequency + parameters.aero.wagnerRate(wagnerGainIndex));
    end
end
end
