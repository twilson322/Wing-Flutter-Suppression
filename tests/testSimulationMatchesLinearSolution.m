function testSimulationMatchesLinearSolution()
%Without control, the time simulation follows the exact linear solution expm(A*t)*initialState
%within one part in a million of the initial state. With control, a disturbance small enough to stay
%inside the actuator's limits gives the same response with the limits on as off.
parameters = wing.defaultParameters();
initialState = zeros(8, 1);
initialState(2) = 0.5 * pi / 180;
run = wing.sim.simulate(parameters, 120, [], initialState, 0.5, false);
model = wing.model.sectionModel(120, parameters);
exact = expm(model.A * run.time(end)) * initialState;
assert(norm(run.state(end, :)' - exact) < 1e-6 * norm(initialState), ...
    'simulation differs from the linear solution by %.2g of the initial state', ...
    norm(run.state(end, :)' - exact) / norm(initialState));
design = wing.control.lqrDesign(parameters, 150);
initialState(2) = 0.01 * pi / 180;
free = wing.sim.simulate(parameters, 150, design.gain, initialState, 1, false);
limited = wing.sim.simulate(parameters, 150, design.gain, initialState, 1, true);
assert(max(abs(free.state(:, 8))) < parameters.actuator.maxRate_radps, ...
    'test disturbance already reaches the rate limit');
assert(max(abs(free.state(:) - limited.state(:))) < 1e-12, ...
    'limits change a response that stays inside them');
end
