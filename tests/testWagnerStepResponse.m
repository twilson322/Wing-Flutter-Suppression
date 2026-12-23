function testWagnerStepResponse()
%A step in the downwash Q drives the circulatory load through the lag states as Jones' Wagner
%function phi(s) = 1 - 0.165*exp(-0.0455*s) - 0.335*exp(-0.3*s), with s the distance travelled in
%semichords, at any airspeed.
parameters = wing.defaultParameters();
semichord = parameters.section.semichord_m;
for speed = [60, 180]
    rate = parameters.aero.wagnerRate * speed / semichord;
    A = -diag(rate);
    for semichords = [0.5, 2, 10, 40]
        time = semichords * semichord / speed;
        lags = (eye(2) - expm(A * time)) * (1 ./ rate(:));
        effective = (1 - sum(parameters.aero.wagnerGain)) + ...
            (parameters.aero.wagnerGain .* rate) * lags;
        expected = 1 - sum(parameters.aero.wagnerGain .* ...
            exp(-parameters.aero.wagnerRate * semichords));
        assert(abs(effective - expected) < 1e-12, 'Wagner response differs at s = %g, U = %g', ...
            semichords, speed);
    end
end
end
