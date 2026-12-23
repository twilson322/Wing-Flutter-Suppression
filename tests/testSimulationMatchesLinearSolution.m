function testSimulationMatchesLinearSolution()
%Without control, the time simulation follows the exact linear solution expm(A*t)*x0 within one part in a
%million of the initial state. With control, a disturbance small enough to stay inside the actuator's
%limits gives the same response with the limits on as off.
p = wing.defaultParameters();
x0 = zeros(8, 1);
x0(2) = 0.5 * pi / 180;
run = wing.sim.simulate(p, 120, [], x0, 0.5, false);
model = wing.model.sectionModel(120, p);
exact = expm(model.A * run.time(end)) * x0;
assert(norm(run.state(end, :)' - exact) < 1e-6 * norm(x0), 'simulation differs from the linear solution by %.2g of the initial state', norm(run.state(end, :)' - exact) / norm(x0));
design = wing.control.lqrDesign(p, 150);
x0(2) = 0.01 * pi / 180;
free = wing.sim.simulate(p, 150, design.gain, x0, 1, false);
limited = wing.sim.simulate(p, 150, design.gain, x0, 1, true);
assert(max(abs(free.state(:, 8))) < p.actuator.maxRate_radps, 'test disturbance already reaches the rate limit');
assert(max(abs(free.state(:) - limited.state(:))) < 1e-12, 'limits change a response that stays inside them');
end
