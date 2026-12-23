# Active Flutter Suppression and Gust Load Alleviation on a Flexible Wing

A wing section with the Goland wing's mass and stiffness flutters at 133.1 m/s. A trailing-edge flap under a fixed-gain LQR keeps it stable up to 181 m/s, and the flap actuator's rate limit decides how large a disturbance it can recover.

The project is built in three parts, each checked before the next is built on it:

1. **Typical section and LQR flutter suppression** (done): pitch and plunge with a flap, Theodorsen loads with Jones' Wagner approximation, the flutter point, and a fixed-gain LQR checked across airspeed with the actuator's limits.
2. **Whole wing with accelerometer feedback** (done): the finite-element Goland wing against its published flutter point, a Kalman filter and LQR gains scheduled on airspeed, and 1-cos gust loads.
3. **Freeplay, limits and uncertainty** (done): limit cycles from play in the flap drive against a describing-function prediction, the largest gust the rate-limited flap can catch, and a Monte Carlo over mass and stiffness.

Project page: https://whoistristanwilson.com/flutter-suppression/

## Parts 2 and 3 Results

- Whole wing: flutter at 137.4 m/s and 69.4 rad/s against 137 m/s and 70.7 rad/s published (Goland and Luke). Doubling the elements changes the speed by 0.04%.
- Feedback from two wingtip accelerometers: stable to 186 m/s, 34% above flutter. A single design at 150 m/s reaches 187 m/s, so scheduling added no range.
- Design gusts at 125 m/s: the largest root bending moment falls by 22%.
- 0.5° of freeplay causes limit cycles only from 140 m/s, 15 to 31% larger than the describing-function prediction.
- 500 random wings: 95% stay stable to 184 m/s with the nominal controller, and 2% go unstable below 150 m/s.

## Part 1 Results

- Benchmark airfoil (Lee, Price and Wong, mass ratio 100): flutter speed index 6.2851 against 6.2851 published.
- Wing section: flutter at 133.1 m/s and 11.2 Hz. The separately built k method gives 133.1 m/s with the same approximation and 132.3 m/s with the exact Theodorsen function.
- Static divergence at 252 m/s and flap reversal at 166 m/s.
- LQR designed at 153 m/s (1.15 times flutter), used unchanged at every speed: stable from 3 m/s to 181 m/s, where it fails at zero frequency past flap reversal. At the design speed the loop gain can fall to 0.36 times nominal, the phase margin is 64° at 15.0 Hz and the delay margin is 11.8 ms.
- With the actuator's 60°/s rate limit, the largest recoverable tilt at the design speed is 2.03°. The controller asks for 61°/s of flap rate per degree of tilt there.

## Running It

```matlab
cd tests
runAllTests            % 15 tests, about 10 s
cd ..
addpath scripts
runStudy('flutter')    % under a minute
runStudy('control')    % about 5 minutes
runStudy('span')
runStudy('output')
runStudy('gust')
runStudy('freeplay')
runStudy('monteCarlo') % about 5 minutes
```

Then `python3 tools/export_web_data.py <site page folder> <site projects.json>` writes the page's data and this README from `results/`.

## Layout

- `+wing/defaultParameters.m`: every tunable value
- `+wing/+model`: Theodorsen's constants, the state-space section, the k method and the flutter search
- `+wing/+control`: the Riccati solver, the LQR design, loop margins and the closed loop
- `+wing/+span`: the finite-element wing, its controller, the gusts and the time simulation
- `+wing/+sim`: the time simulation with the actuator's rate and travel limits
- `+wing/+analysis`: the studies
- `tests`: the automated tests
