function parameters = defaultParameters()
%DEFAULTPARAMETERS Every tunable value in the project, in SI units unless the name says otherwise.
%   Part 1 is a wing section in pitch and plunge with a trailing-edge flap. Its mass and geometry
%   are the Goland wing's, and its spring rates give the Goland wing's first bending and torsion
%   frequencies. Chordwise positions are in semichords aft of midchord, as in Theodorsen's theory.
parameters.air.density_kgpm3 = 1.225;

parameters.section.semichord_m = 0.9144;
parameters.section.elasticAxis = -0.34;
parameters.section.cgOffset = 0.20;
parameters.section.mass_kgpm = 35.71;
parameters.section.inertiaAboutElasticAxis_kgm = 8.64;
parameters.section.plungeFrequency_radps = 49.5;
parameters.section.pitchFrequency_radps = 87.0;
parameters.section.dampingRatio = 0;

% Flap hinge at 80% chord, so a 20% chord flap. The flap is massless and driven by its actuator.
parameters.flap.hinge = 0.6;
parameters.actuator.bandwidth_radps = 60;
parameters.actuator.dampingRatio = 0.7;
parameters.actuator.maxRate_radps = 60 * pi / 180;
parameters.actuator.maxAngle_rad = 15 * pi / 180;

% R. T. Jones' approximation of the Wagner function: phi(s) = 1 - sum(gain .* exp(-rate * s)), with
% s the distance travelled in semichords.
parameters.aero.wagnerGain = [0.165, 0.335];
parameters.aero.wagnerRate = [0.0455, 0.3];

parameters.sweep.speeds_mps = 40:2:260;
parameters.sweep.tolerance_mps = 1e-4;

% LQR on the full model at designSpeedFactor times the open-loop flutter speed. Weights penalize
% plunge, pitch and flap command at the reference sizes below.
parameters.control.designSpeedFactor = 1.15;
parameters.control.plungeReference_m = 0.02;
parameters.control.pitchReference_rad = 1 * pi / 180;
parameters.control.flapReference_rad = 3 * pi / 180;
parameters.control.rate_Hz = 500;

% Time simulation and the disturbance study: an initial pitch is released at each speed and the
% controller, with the actuator's rate and travel limits, has to bring the section back.
parameters.sim.step_s = 2.5e-4;
parameters.sim.duration_s = 4;
% A run counts as recovered when the pitch over its last half second stays below this share of the
% initial pitch.
parameters.sim.recoveredShare = 0.1;
parameters.study.speedFactors = 0.8:0.05:1.35;
parameters.study.smallestPitch_rad = 0.005 * pi / 180;
parameters.study.largestPitch_rad = 20 * pi / 180;
parameters.study.examplePitch_rad = 3 * pi / 180;

% Benchmark: the two-degree-of-freedom airfoil of Lee, Price and Wong, with the same aerodynamics.
parameters.benchmark.massRatio = 100;
parameters.benchmark.elasticAxis = -0.5;
parameters.benchmark.cgOffset = 0.25;
parameters.benchmark.radiusOfGyration = 0.5;
parameters.benchmark.frequencyRatio = 0.2;
parameters.benchmark.publishedFlutterSpeed = 6.2851;

% The whole Goland wing: a cantilever of the section above with these beam properties. The published
% strip-theory flutter point is Goland and Luke's.
parameters.span.length_m = 6.096;
parameters.span.bendingStiffness_Nm2 = 9.77e6;
parameters.span.torsionStiffness_Nm2 = 0.987e6;
parameters.span.elements = 16;
parameters.span.modes = 6;
parameters.span.elementSweep = [2, 4, 8, 16, 32];
parameters.span.modeSweep = 2:10;
parameters.span.dampingRatio = 0.005;
parameters.span.publishedFlutterSpeed_mps = 137;
parameters.span.publishedFlutterFrequency_radps = 70.7;
% The flap covers the outer part of the span.
parameters.span.flapFrom = 0.6;
parameters.span.flapTo = 0.95;

% Output feedback from two accelerometers at the wingtip, at these chordwise positions in semichords
% aft of midchord. A steady-state Kalman filter feeds LQR gains, both designed at each speed in
% designSpeeds_mps and interpolated on airspeed in flight.
parameters.output.sensorPosition = [-0.8, 0.8];
parameters.output.accelerometerNoise_mps2 = 0.3;
parameters.output.gustSd_mps = 1.5;
parameters.output.gustLength_m = 150;
parameters.output.designSpeeds_mps = 100:10:200;
parameters.output.fixedDesignSpeed_mps = 150;
parameters.output.designModes = 3;
parameters.output.rate_Hz = 500;
% A smaller tip reference works the flap harder against gust loads and gives up speed range
% (results/study_output.mat).
parameters.output.tipReference_m = 0.01;
parameters.output.tipReferenceSweep_m = [0.005, 0.0075, 0.01, 0.015, 0.02, 0.03, 0.05];
parameters.output.twistReference_rad = 1 * pi / 180;
parameters.output.flapReference_rad = 3 * pi / 180;

% One-minus-cosine gusts from CS-25: gradient distances and a design gust that grows with the sixth
% root of the distance. Kussner's function follows the usual two-exponential approximation.
parameters.gust.gradients_m = [9, 15, 30, 45, 60, 75, 90, 107];
parameters.gust.referenceVelocity_mps = 17.07 * 0.5;
parameters.gust.referenceGradient_m = 107;
parameters.gust.kussnerGain = [0.5, 0.5];
parameters.gust.kussnerRate = [0.13, 1.0];
parameters.gust.speed_mps = 125;
parameters.gust.duration_s = 4;

% Freeplay in the flap's drive: the flap trails the actuator by up to half the play.
parameters.freeplay.play_rad = 0.5 * pi / 180;
parameters.freeplay.playSweep_rad = [0.125, 0.25, 0.5, 1, 2] * pi / 180;
parameters.freeplay.speeds_mps = 100:5:170;
parameters.freeplay.duration_s = 12;
% Starting speed of the first mode, in mass-normalized units: a tip speed of a few millimeters per
% second.
parameters.freeplay.kick = 0.05;
% The flap follows its worn drive this fast.
parameters.freeplay.hingeBandwidth_radps = 1500;

% Unknown wings: one standard deviation of each quantity as a share of its nominal value, and of the
% center of mass position in semichords.
parameters.monteCarlo.draws = 500;
parameters.monteCarlo.massSd = 0.05;
parameters.monteCarlo.inertiaSd = 0.05;
parameters.monteCarlo.bendingSd = 0.05;
parameters.monteCarlo.torsionSd = 0.05;
parameters.monteCarlo.cgSd = 0.02;
parameters.monteCarlo.seed = 7;
end
