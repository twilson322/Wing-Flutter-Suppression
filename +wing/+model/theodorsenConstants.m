function T = theodorsenConstants(c, a)
%THEODORSENCONSTANTS Theodorsen's T functions (NACA Report 496) for a flap hinged at c and an elastic
%   axis at a, both in semichords aft of midchord.
r = sqrt(1 - c^2);
g = acos(c);
T.T1 = -(2 + c^2) / 3 * r + c * g;
T.T3 = -(1 - c^2) / 8 * (5 * c^2 + 4) + c * (7 + 2 * c^2) * r * g / 4 - (1/8 + c^2) * g^2;
T.T4 = c * r - g;
T.T5 = -(1 - c^2) - g^2 + 2 * c * r * g;
T.T7 = c * (7 + 2 * c^2) * r / 8 - (1/8 + c^2) * g;
T.T8 = -(1 + 2 * c^2) * r / 3 + c * g;
T.T9 = ((1 - c^2)^(3/2) / 3 + a * T.T4) / 2;
T.T10 = r + g;
T.T11 = (2 - c) * r + (1 - 2 * c) * g;
T.T12 = (2 + c) * r - (1 + 2 * c) * g;
T.T13 = (-T.T7 - (c - a) * T.T1) / 2;
end
