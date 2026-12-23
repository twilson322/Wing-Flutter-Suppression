function T = theodorsenConstants(hinge, elasticAxis)
%THEODORSENCONSTANTS Theodorsen's T functions (NACA Report 496) for a flap hinged at c and an
%   elastic axis at a, both in semichords aft of midchord.
root = sqrt(1 - hinge^2);
hingeAngle = acos(hinge);
T.T1 = -(2 + hinge^2) / 3 * root + hinge * hingeAngle;
T.T3 = -(1 - hinge^2) / 8 * (5 * hinge^2 + 4) + hinge * (7 + 2 * hinge^2) * root * hingeAngle / ...
    4 - (1/8 + hinge^2) * hingeAngle^2;
T.T4 = hinge * root - hingeAngle;
T.T5 = -(1 - hinge^2) - hingeAngle^2 + 2 * hinge * root * hingeAngle;
T.T7 = hinge * (7 + 2 * hinge^2) * root / 8 - (1/8 + hinge^2) * hingeAngle;
T.T8 = -(1 + 2 * hinge^2) * root / 3 + hinge * hingeAngle;
T.T9 = ((1 - hinge^2)^(3/2) / 3 + elasticAxis * T.T4) / 2;
T.T10 = root + hingeAngle;
T.T11 = (2 - hinge) * root + (1 - 2 * hinge) * hingeAngle;
T.T12 = (2 + hinge) * root - (1 + 2 * hinge) * hingeAngle;
T.T13 = (-T.T7 - (hinge - elasticAxis) * T.T1) / 2;
end
