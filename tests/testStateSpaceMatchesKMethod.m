function testStateSpaceMatchesKMethod()
%The time-domain state-space model and the frequency-domain k method, built separately from
%Theodorsen's harmonic loads with the same Wagner approximation, give the section's flutter speed
%and frequency within 0.1%. With the exact Theodorsen function the k method stays within 2% of both.
parameters = wing.defaultParameters();
[speed, frequency] = wing.model.flutterPoint(parameters);
[kSpeed, kFrequency] = wing.model.kMethodFlutter(parameters, 'jones');
[exactSpeed, ~] = wing.model.kMethodFlutter(parameters, 'exact');
assert(abs(kSpeed / speed - 1) < 1e-3 && abs(kFrequency / frequency - 1) < 1e-3, ...
    'state space %.3f m/s, k method %.3f m/s', speed, kSpeed);
assert(abs(exactSpeed / speed - 1) < 0.02, ...
    'exact Theodorsen flutter speed %.3f m/s is more than 2%% from %.3f m/s', exactSpeed, speed);
end
