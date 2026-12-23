function testOutputFeedbackAcrossSpeed()
%TESTOUTPUTFEEDBACKACROSSSPEED The scheduled controller holds the six-mode wing stable from well below to
%   20% above the flutter speed although it was designed on three modes, and the time simulation settles
%   where the eigenvalues say it should.
p = wing.defaultParameters();
s = wing.span.structure(p);
designs = wing.span.designSchedule(p, s);
for U = [60, 100, 140, 165]
    plant = wing.span.wingModel(U, p, s);
    [~, stable] = wing.span.closedLoop(plant, wing.span.scheduledController(designs, U), p);
    assert(stable, 'unstable at %d m/s', U);
end
initial = zeros(size(plant.A, 1), 1);
initial(plant.index.qd(1)) = 0.05;
options = struct('gust', @(time) 0, 'duration_s', 3, 'wings', 1, 'play_rad', 0, 'noise', 0, 'initial', initial);
run = wing.span.simulate(plant, wing.span.scheduledController(designs, U), p, options);
swing = @(values) max(values) - min(values);
assert(swing(run.tipTwist(end - 100:end)) < 0.05 * swing(run.tipTwist), 'the simulated wing kept oscillating');
open = wing.span.simulate(plant, [], p, options);
assert(max(abs(open.tipTwist(end - 50:end))) > 10 * max(abs(open.tipTwist(1:100))), 'without control the wing should flutter');
end
