function p = defaultParameters()
%DEFAULTPARAMETERS Every tunable value in the project, in SI units unless the name says otherwise.
%   Part 1 is a wing section in pitch and plunge with a trailing-edge flap. Its mass and geometry are the
%   Goland wing's, and its spring rates give the Goland wing's first bending and torsion frequencies.
%   Chordwise positions are in semichords aft of midchord, as in Theodorsen's theory.
p.air.density_kgpm3 = 1.225;

p.section.semichord_m = 0.9144;
p.section.elasticAxis = -0.34;
p.section.cgOffset = 0.20;
p.section.mass_kgpm = 35.71;
p.section.inertiaAboutElasticAxis_kgm = 8.64;
p.section.plungeFrequency_radps = 49.5;
p.section.pitchFrequency_radps = 87.0;
p.section.dampingRatio = 0;

% Flap hinge at 80% chord, so a 20% chord flap. The flap is massless and driven by its actuator.
p.flap.hinge = 0.6;
p.actuator.bandwidth_radps = 60;
p.actuator.dampingRatio = 0.7;
p.actuator.maxRate_radps = 60 * pi / 180;
p.actuator.maxAngle_rad = 15 * pi / 180;

% R. T. Jones' approximation of the Wagner function: phi(s) = 1 - sum(gain .* exp(-rate * s)), with s
% the distance travelled in semichords.
p.aero.wagnerGain = [0.165, 0.335];
p.aero.wagnerRate = [0.0455, 0.3];

p.sweep.speeds_mps = 40:2:260;
p.sweep.tolerance_mps = 1e-4;

% LQR on the full model at designSpeedFactor times the open-loop flutter speed. Weights penalize
% plunge, pitch and flap command at the reference sizes below.
p.control.designSpeedFactor = 1.15;
p.control.plungeReference_m = 0.02;
p.control.pitchReference_rad = 1 * pi / 180;
p.control.flapReference_rad = 3 * pi / 180;
p.control.rate_Hz = 500;

% Time simulation and the disturbance study: an initial pitch is released at each speed and the
% controller, with the actuator's rate and travel limits, has to bring the section back.
p.sim.step_s = 2.5e-4;
p.sim.duration_s = 4;
% A run counts as recovered when the pitch over its last half second stays below this share of the
% initial pitch.
p.sim.recoveredShare = 0.1;
p.study.speedFactors = 0.8:0.05:1.35;
p.study.smallestPitch_rad = 0.005 * pi / 180;
p.study.largestPitch_rad = 20 * pi / 180;
p.study.examplePitch_rad = 3 * pi / 180;

% Benchmark: the two-degree-of-freedom airfoil of Lee, Price and Wong, with the same aerodynamics.
p.benchmark.massRatio = 100;
p.benchmark.elasticAxis = -0.5;
p.benchmark.cgOffset = 0.25;
p.benchmark.radiusOfGyration = 0.5;
p.benchmark.frequencyRatio = 0.2;
p.benchmark.publishedFlutterSpeed = 6.2851;

% The whole Goland wing: a cantilever of the section above with these beam properties. The published
% strip-theory flutter point is Goland and Luke's.
p.span.length_m = 6.096;
p.span.bendingStiffness_Nm2 = 9.77e6;
p.span.torsionStiffness_Nm2 = 0.987e6;
p.span.elements = 16;
p.span.modes = 6;
p.span.elementSweep = [2, 4, 8, 16, 32];
p.span.modeSweep = 2:10;
p.span.dampingRatio = 0.005;
p.span.publishedFlutterSpeed_mps = 137;
p.span.publishedFlutterFrequency_radps = 70.7;
% The flap covers the outer part of the span.
p.span.flapFrom = 0.6;
p.span.flapTo = 0.95;

% Output feedback from two accelerometers at the wingtip, at these chordwise positions in semichords aft
% of midchord. A steady-state Kalman filter feeds LQR gains, both designed at each speed in
% designSpeeds_mps and interpolated on airspeed in flight.
p.output.sensorPosition = [-0.8, 0.8];
p.output.accelerometerNoise_mps2 = 0.3;
p.output.gustSd_mps = 1.5;
p.output.gustLength_m = 150;
p.output.designSpeeds_mps = 100:10:200;
p.output.fixedDesignSpeed_mps = 150;
p.output.designModes = 3;
p.output.rate_Hz = 500;
% A smaller tip reference works the flap harder against gust loads and gives up speed range
% (results/study_output.mat).
p.output.tipReference_m = 0.01;
p.output.tipReferenceSweep_m = [0.005, 0.0075, 0.01, 0.015, 0.02, 0.03, 0.05];
p.output.twistReference_rad = 1 * pi / 180;
p.output.flapReference_rad = 3 * pi / 180;

% One-minus-cosine gusts from CS-25: gradient distances and a design gust that grows with the sixth root
% of the distance. Kussner's function follows the usual two-exponential approximation.
p.gust.gradients_m = [9, 15, 30, 45, 60, 75, 90, 107];
p.gust.referenceVelocity_mps = 17.07 * 0.5;
p.gust.referenceGradient_m = 107;
p.gust.kussnerGain = [0.5, 0.5];
p.gust.kussnerRate = [0.13, 1.0];
p.gust.speed_mps = 125;
p.gust.duration_s = 4;

% Freeplay in the flap's drive: the flap trails the actuator by up to half the play.
p.freeplay.play_rad = 0.5 * pi / 180;
p.freeplay.playSweep_rad = [0.125, 0.25, 0.5, 1, 2] * pi / 180;
p.freeplay.speeds_mps = 100:5:170;
p.freeplay.duration_s = 12;
% Starting speed of the first mode, in mass-normalized units: a tip speed of a few millimeters per second.
p.freeplay.kick = 0.05;
% The flap follows its worn drive this fast.
p.freeplay.hingeBandwidth_radps = 1500;

% Unknown wings: one standard deviation of each quantity as a share of its nominal value, and of the
% center of mass position in semichords.
p.monteCarlo.draws = 500;
p.monteCarlo.massSd = 0.05;
p.monteCarlo.inertiaSd = 0.05;
p.monteCarlo.bendingSd = 0.05;
p.monteCarlo.torsionSd = 0.05;
p.monteCarlo.cgSd = 0.02;
p.monteCarlo.seed = 7;
end
