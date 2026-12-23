function C = theodorsenFunction(k, form, p)
%THEODORSENFUNCTION Theodorsen's lift deficiency function C(k) at reduced frequency k = omega * b / U.
%   form 'exact' uses Hankel functions, C = H1(k) / (H1(k) + i*H0(k)) with H the Hankel functions of the
%   second kind. form 'jones' is the frequency response of the Wagner approximation in p.aero.
if strcmp(form, 'exact')
    H0 = besselj(0, k) - 1i * bessely(0, k);
    H1 = besselj(1, k) - 1i * bessely(1, k);
    C = H1 ./ (H1 + 1i * H0);
else
    C = ones(size(k));
    for n = 1:numel(p.aero.wagnerGain)
        C = C - p.aero.wagnerGain(n) * 1i * k ./ (1i * k + p.aero.wagnerRate(n));
    end
end
end
