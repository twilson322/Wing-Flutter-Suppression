function testWagnerStepResponse()
%A step in the downwash Q drives the circulatory load through the lag states as Jones' Wagner function
%phi(s) = 1 - 0.165*exp(-0.0455*s) - 0.335*exp(-0.3*s), with s the distance travelled in semichords, at
%any airspeed.
p = wing.defaultParameters();
b = p.section.semichord_m;
for U = [60, 180]
    rate = p.aero.wagnerRate * U / b;
    A = -diag(rate);
    for s = [0.5, 2, 10, 40]
        t = s * b / U;
        lags = (eye(2) - expm(A * t)) * (1 ./ rate(:));
        effective = (1 - sum(p.aero.wagnerGain)) + (p.aero.wagnerGain .* rate) * lags;
        expected = 1 - sum(p.aero.wagnerGain .* exp(-p.aero.wagnerRate * s));
        assert(abs(effective - expected) < 1e-12, 'Wagner response differs at s = %g, U = %g', s, U);
    end
end
end
