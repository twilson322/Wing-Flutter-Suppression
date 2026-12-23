function testLqrMarginsAtDesignSpeed()
%With full-state feedback the LQR keeps its guaranteed margins at the flap command: the loop gain
%can halve (6 dB down) and the phase margin is at least 60 degrees.
parameters = wing.defaultParameters();
flutterSpeed = wing.model.flutterPoint(parameters);
speed = parameters.control.designSpeedFactor * flutterSpeed;
design = wing.control.lqrDesign(parameters, speed);
margins = wing.control.loopMargins(wing.model.sectionModel(speed, parameters), design.gain);
assert(margins.lowerGain <= 0.5, 'loop stays stable only down to %.2f of the design gain', ...
    margins.lowerGain);
assert(margins.phase_deg >= 60, 'phase margin %.1f degrees is below the LQR guarantee', ...
    margins.phase_deg);
end
