function testOutputFeedbackAcrossSpeed()
%TESTOUTPUTFEEDBACKACROSSSPEED The scheduled controller holds the six-mode wing stable from well
%   below to 20% above the flutter speed although it was designed on three modes, and the time
%   simulation settles where the eigenvalues say it should.
parameters = wing.defaultParameters();
section = wing.span.structure(parameters);
designs = wing.span.designSchedule(parameters, section);
for speed = [60, 100, 140, 165]
    plant = wing.span.wingModel(speed, parameters, section);
    [~, stable] = wing.span.closedLoop(plant, wing.span.scheduledController(designs, speed), ...
        parameters);
    assert(stable, 'unstable at %d m/s', speed);
end
initial = zeros(size(plant.A, 1), 1);
initial(plant.index.qd(1)) = 0.05;
options = struct('gust', @(time) 0, 'duration_s', 3, 'wings', 1, 'play_rad', 0, 'noise', 0, ...
    'initial', initial);
run = wing.span.simulate(plant, wing.span.scheduledController(designs, speed), parameters, options);
swing = @(values) max(values) - min(values);
assert(swing(run.tipTwist(end - 100:end)) < 0.05 * swing(run.tipTwist), ...
    'the simulated wing kept oscillating');
open = wing.span.simulate(plant, [], parameters, options);
assert(max(abs(open.tipTwist(end - 50:end))) > 10 * max(abs(open.tipTwist(1:100))), ...
    'without control the wing should flutter');
end
