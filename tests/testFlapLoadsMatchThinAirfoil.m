function testFlapLoadsMatchThinAirfoil()
%In steady flow the flap's lift slope is 2*(pi - theta + sin(theta)) and its quarter-chord moment
%slope is -sin(theta)*(1 - cos(theta))/2 per unit dynamic pressure and chord, with cos(theta) = -c
%the hinge position in thin-airfoil coordinates (Glauert). A flap hinged at the trailing edge gives
%nothing.
for hinge = [-0.2, 0.3, 0.6, 0.9]
    T = wing.model.theodorsenConstants(hinge, -0.5);
    theta = acos(-hinge);
    assert(abs(2 * T.T10 - 2 * (pi - theta + sin(theta))) < 1e-12, ...
        'flap lift slope differs from thin-airfoil theory at c = %g', hinge);
    assert(abs(-(T.T4 + T.T10) / 2 + sin(theta) * (1 - cos(theta)) / 2) < 1e-12, ...
        'flap moment slope differs from thin-airfoil theory at c = %g', hinge);
end
T = wing.model.theodorsenConstants(1, -0.5);
values = [T.T1, T.T3, T.T4, T.T5, T.T7, T.T8, T.T10, T.T11, T.T12];
assert(all(abs(values) < 1e-12), 'a flap hinged at the trailing edge still produces loads');
end
