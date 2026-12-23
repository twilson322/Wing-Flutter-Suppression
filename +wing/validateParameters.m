function validateParameters(p)
%VALIDATEPARAMETERS Rejects values that would make the model meaningless, naming the parameter.
check(p.air.density_kgpm3 > 0, 'air.density_kgpm3 must be positive');
check(p.section.semichord_m > 0 && p.section.mass_kgpm > 0, 'section.semichord_m and section.mass_kgpm must be positive');
check(abs(p.section.elasticAxis) < 1, 'section.elasticAxis must lie on the chord, between -1 and 1');
check(abs(p.section.elasticAxis + p.section.cgOffset) < 1, 'section.cgOffset puts the center of mass off the chord');
check(p.section.inertiaAboutElasticAxis_kgm > p.section.mass_kgpm * (p.section.semichord_m * p.section.cgOffset)^2, 'section.inertiaAboutElasticAxis_kgm must exceed mass times the center of mass offset squared');
check(p.section.plungeFrequency_radps > 0 && p.section.pitchFrequency_radps > 0, 'section frequencies must be positive');
check(p.section.dampingRatio >= 0, 'section.dampingRatio cannot be negative');
check(p.flap.hinge > p.section.elasticAxis && p.flap.hinge < 1, 'flap.hinge must lie between the elastic axis and the trailing edge');
check(p.actuator.bandwidth_radps > 0 && p.actuator.dampingRatio > 0, 'actuator.bandwidth_radps and actuator.dampingRatio must be positive');
check(p.actuator.maxRate_radps > 0 && p.actuator.maxAngle_rad > 0, 'actuator.maxRate_radps and actuator.maxAngle_rad must be positive');
check(all(p.aero.wagnerGain > 0) && sum(p.aero.wagnerGain) < 1 && all(p.aero.wagnerRate > 0), 'aero.wagnerGain and aero.wagnerRate do not describe a Wagner function');
check(all(diff(p.sweep.speeds_mps) > 0) && p.sweep.speeds_mps(1) > 0, 'sweep.speeds_mps must be positive and increasing');
check(p.control.designSpeedFactor >= 1, 'control.designSpeedFactor must be at least 1');
check(p.sim.recoveredShare > 0 && p.sim.recoveredShare < 1, 'sim.recoveredShare must be between 0 and 1');
check(p.study.smallestPitch_rad > 0 && p.study.largestPitch_rad > p.study.smallestPitch_rad, 'study pitch range must be positive and increasing');
check(p.control.rate_Hz > 0 && p.sim.step_s > 0 && p.sim.step_s * p.control.rate_Hz <= 1, 'sim.step_s must be no longer than the control period');
end

function check(condition, message)
if ~condition
    error('wing:invalidParameter', '%s', message);
end
end
