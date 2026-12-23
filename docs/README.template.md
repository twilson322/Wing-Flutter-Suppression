# Active Flutter Suppression and Gust Load Alleviation on a Flexible Wing

A wing section with the Goland wing's mass and stiffness flutters at {flutterSpeed} m/s. A trailing-edge flap under a fixed-gain LQR keeps it stable up to {stableTo} m/s, and the flap actuator's rate limit decides how large a disturbance it can recover.

The project is built in three parts, each checked before the next is built on it:

1. **Typical section and LQR flutter suppression** (done): pitch and plunge with a flap, Theodorsen loads with Jones' Wagner approximation, the flutter point, and a fixed-gain LQR checked across airspeed with the actuator's limits.
2. **Whole wing with accelerometer feedback** (done): the finite-element Goland wing against its published flutter point, a Kalman filter and LQR gains scheduled on airspeed, and 1-cos gust loads.
3. **Freeplay, limits and uncertainty** (done): limit cycles from play in the flap drive against a describing-function prediction, the largest gust the rate-limited flap can catch, and a Monte Carlo over mass and stiffness.

Project page: {siteUrl}

## Parts 2 and 3 Results

- Whole wing: flutter at {wingFlutter} m/s and {wingFlutterRad} rad/s against {publishedFlutter} m/s and {publishedFlutterRad} rad/s published (Goland and Luke). Doubling the elements changes the speed by {meshChange}%.
- Feedback from two wingtip accelerometers: stable to {scheduledTop} m/s, {scheduledGain}% above flutter. A single design at {fixedDesign} m/s reaches {fixedTop} m/s, so scheduling added no range.
- Design gusts at {gustSpeed} m/s: the largest root bending moment falls by {gustCut}%.
- {playDeg}° of freeplay causes limit cycles only from {cycleFrom} m/s, {cycleUnderPrediction} to {cycleOverPrediction}% larger than the describing-function prediction.
- {monteDraws} random wings: 95% stay stable to {monteClosedLow} m/s with the nominal controller, and {monteEarlyShare}% go unstable below 150 m/s.

## Part 1 Results

- Benchmark airfoil (Lee, Price and Wong, mass ratio {benchmarkMassRatio}): flutter speed index {benchmarkSpeed} against {benchmarkPublished} published.
- Wing section: flutter at {flutterSpeed} m/s and {flutterFrequencyHz} Hz. The separately built k method gives {kJonesSpeed} m/s with the same approximation and {kExactSpeed} m/s with the exact Theodorsen function.
- Static divergence at {divergenceSpeed} m/s and flap reversal at {reversalSpeed} m/s.
- LQR designed at {designSpeed} m/s (1.15 times flutter), used unchanged at every speed: stable from {stableFrom} m/s to {stableTo} m/s, where it fails at zero frequency past flap reversal. At the design speed the loop gain can fall to {lowerGain} times nominal, the phase margin is {phaseMargin}° at {crossoverHz} Hz and the delay margin is {delayMs} ms.
- With the actuator's {actuatorRateDeg}°/s rate limit, the largest recoverable tilt at the design speed is {recoverableDesignDeg}°. The controller asks for {rateDemand}°/s of flap rate per degree of tilt there.

## Running It

```matlab
cd tests
runAllTests            % {testCount} tests, about {testSeconds} s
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
