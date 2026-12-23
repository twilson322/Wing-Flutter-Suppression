"""Fills docs/page.template.json and docs/README.template.md with numbers, charts and the simulation data
from the saved studies, and writes the project page's data file, its entry in the site registry and
README.md.

Run from the repository root after the studies and tests:
    python3 tools/export_web_data.py <site project folder> <site registry projects.json>
Every number on the page and in the README comes from results/. The script stops if a study no longer
supports a sentence the template states.
"""
import json
import math
import re
import sys
from pathlib import Path

import numpy as np
import scipy.io as sio

from wing_results import wing_numbers

SLUG = "flutter-suppression"
SITE_URL = f"https://whoistristanwilson.com/{SLUG}/"
DRAW_SCALE = 6
BREAK_DEG = 12
PLOT_LIMIT_DEG = 10


def load(name):
    return sio.loadmat(Path("results") / name, squeeze_me=True, struct_as_record=False)["study"]


def plain(value):
    if hasattr(value, "_fieldnames"):
        return {field: plain(getattr(value, field)) for field in value._fieldnames}
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, np.generic):
        return value.item()
    return value


def rounded(values, digits):
    return [None if not math.isfinite(v) else round(float(v), digits) for v in np.ravel(values)]


def fixed(value, digits):
    return f"{value:.{digits}f}"


def hz(radps, digits=1):
    return fixed(radps / (2 * math.pi), digits)


def pitch_trace(run, step=0.01, limit=PLOT_LIMIT_DEG):
    """Pitch in degrees every `step` seconds, ending where it first passes `limit`."""
    stride = max(1, round(step / (run.time[1] - run.time[0])))
    pitch = np.degrees(np.atleast_2d(run.state)[::stride, 1])
    over = np.flatnonzero(np.abs(pitch) > limit)
    if over.size:
        pitch = pitch.astype(float).copy()
        pitch[over[0] + 1:] = np.nan
    return pitch


def test_summary():
    lines = [line for line in Path("results/tests.txt").read_text().splitlines() if re.search(r"\b(PASS|FAIL)\b", line)]
    failed = [line for line in lines if "FAIL" in line]
    if failed:
        sys.exit("tests failed, fix them before exporting:\n" + "\n".join(failed))
    seconds = sum(float(m.group(1)) for line in lines for m in [re.search(r"\(([\d.]+) s\)", line)] if m)
    return {"testCount": str(len(lines)), "testSeconds": f"{10 * math.ceil(seconds / 10):.0f}"}


def fill(value, numbers):
    if isinstance(value, str):
        missing = set(re.findall(r"{(\w+)}", value)) - numbers.keys()
        if missing:
            sys.exit(f"template uses numbers the exporter does not compute: {', '.join(sorted(missing))}")
        return value.format(**numbers)
    if isinstance(value, list):
        return [fill(v, numbers) for v in value]
    if isinstance(value, dict):
        return {k: fill(v, numbers) for k, v in value.items()}
    return value


def main(site_folder, registry_path):
    flutter = load("study_flutter.mat")
    control = load("study_control.mat")
    p = flutter.parameters
    s = p.section
    a = p.actuator
    margins = control.margins
    factors = np.atleast_1d(control.speedFactors)
    recoverable = np.degrees(np.atleast_1d(control.recoverable_rad))
    example_deg = math.degrees(p.study.examplePitch_rad)

    # Sentences the template states, checked against the data.
    if not (control.limitFrequency < 1e-6):
        sys.exit("the controlled section no longer fails at zero frequency; update the reversal result")
    if not (flutter.reversalSpeed < control.stableTo < flutter.divergenceSpeed):
        sys.exit("the controller's upper limit is not between flap reversal and divergence; update the text")
    edge = np.degrees(np.atleast_2d(control.exampleLimited.state)[:, 1])
    if np.all(np.abs(edge) < PLOT_LIMIT_DEG) or control.recoverableAtDesign_rad >= p.study.examplePitch_rad:
        sys.exit("the rate-limited example no longer diverges; update the text")
    open_run = np.degrees(np.atleast_2d(control.exampleOpen.state)[:, 1])
    if np.max(np.abs(open_run)) < PLOT_LIMIT_DEG:
        sys.exit("the uncontrolled example no longer passes the plot limit within its run")
    damping = np.atleast_2d(flutter.damping)
    speeds = np.atleast_1d(flutter.speeds)
    bending_ok = np.all(np.diff(damping[speeds <= 260, 0]) > 0)
    if not bending_ok:
        sys.exit("bending damping no longer rises with speed; update the damping result")

    chord = 2 * s.semichord_m
    numbers = {
        "flutterSpeed": fixed(flutter.flutterSpeed, 1), "flutterFrequencyHz": hz(flutter.flutterFrequency),
        "kJonesSpeed": fixed(flutter.kJonesSpeed, 1), "kExactSpeed": fixed(flutter.kExactSpeed, 1),
        "exactDifference": fixed(100 * (flutter.kJonesSpeed - flutter.kExactSpeed) / flutter.kJonesSpeed, 1),
        "benchmarkSpeed": fixed(flutter.benchmark.speed, 4), "benchmarkPublished": fixed(flutter.benchmark.published, 4),
        "benchmarkMassRatio": f"{p.benchmark.massRatio:.0f}",
        "divergenceSpeed": fixed(flutter.divergenceSpeed, 0), "reversalSpeed": fixed(flutter.reversalSpeed, 0),
        "stableTo": fixed(control.stableTo, 0), "stableFrom": fixed(math.ceil(control.stableFrom), 0),
        "stableGain": fixed(100 * (control.stableTo / flutter.flutterSpeed - 1), 0),
        "lowGrowth": f"{np.max(np.atleast_1d(control.closedGrowth)[np.atleast_1d(control.speeds) < control.stableFrom]):.2g}",
        "largestPitchDeg": f"{math.degrees(p.study.largestPitch_rad):.0f}",
        "designSpeed": fixed(control.designSpeed, 0),
        "lowerGain": fixed(margins.lowerGain, 2), "upperGain": f"{margins.upperGain:.0f}",
        "phaseMargin": fixed(margins.phase_deg, 0), "crossoverHz": hz(margins.crossover_radps), "delayMs": fixed(1000 * margins.delay_s, 1),
        # Flap rate per tilt is stored in rad/s per rad, the same number in deg/s per degree.
        "rateDemand": f"{control.rateDemand:.0f}",
        "recoverableDesignDeg": fixed(math.degrees(control.recoverableAtDesign_rad), 2),
        "exampleDeg": fixed(example_deg, 0), "plotLimitDeg": f"{PLOT_LIMIT_DEG}", "durationS": fixed(p.sim.duration_s, 0),
        "recoveredSharePercent": f"{100 * p.sim.recoveredShare:.0f}",
        "stepMs": fixed(1000 * p.sim.step_s, 2), "drawScale": str(DRAW_SCALE), "breakDeg": str(BREAK_DEG),
        "chord": fixed(chord, 2), "elasticAxisPercent": f"{50 * (1 + s.elasticAxis):.0f}",
        "cgPercent": f"{50 * (1 + s.elasticAxis + s.cgOffset):.0f}", "hingePercent": f"{50 * (1 + p.flap.hinge):.0f}",
        "flapPercent": f"{50 * (1 - p.flap.hinge):.0f}",
        "plungeHz": hz(s.plungeFrequency_radps), "pitchHz": hz(s.pitchFrequency_radps),
        "actuatorBandwidth": f"{a.bandwidth_radps:.0f}", "actuatorRateDeg": f"{math.degrees(a.maxRate_radps):.0f}",
        "actuatorTravelDeg": f"{math.degrees(a.maxAngle_rad):.0f}", "siteUrl": SITE_URL,
    }
    numbers.update(test_summary())

    chart_speeds = speeds[speeds <= 260]
    keep = speeds <= 260
    control_speeds = np.atleast_1d(control.speeds)
    shown = (control_speeds >= 20) & (control_speeds <= 260)
    reversal_speeds = speeds[(speeds >= 60) & (speeds <= 240)]
    flap_lift = np.atleast_1d(flutter.flapLift)[(speeds >= 60) & (speeds <= 240)]
    runs = {"open": control.exampleOpen, "unlimited": control.exampleUnlimited, "limited": control.exampleLimited, "edge": control.exampleEdge}
    traces = {k: pitch_trace(v) for k, v in runs.items()}
    length = max(len(t) for t in traces.values())
    time = np.arange(length) * 0.01
    pad = lambda t: np.concatenate([t, np.full(length - len(t), np.nan)])
    charts = {
        "benchmark": {"type": "table", "columns": ["Case", "My state-space model", "k method, same approximation", "k method, exact Theodorsen", "Published"],
                      "rows": [["Benchmark airfoil, speed index", numbers["benchmarkSpeed"], fixed(flutter.benchmark.kJones, 4), fixed(flutter.benchmark.kExact, 4), numbers["benchmarkPublished"]],
                               ["Wing section, flutter speed", f"{numbers['flutterSpeed']} m/s", f"{numbers['kJonesSpeed']} m/s", f"{numbers['kExactSpeed']} m/s", "none"]]},
        "frequency": {"type": "line", "x": rounded(chart_speeds, 0), "xLabel": "Airspeed, m/s", "yLabel": "Frequency, Hz", "digits": 2, "xDigits": 0,
                      "series": [{"name": "Bending mode", "y": rounded(np.atleast_2d(flutter.frequency)[keep, 0] / (2 * math.pi), 3)},
                                 {"name": "Twisting mode", "y": rounded(np.atleast_2d(flutter.frequency)[keep, 1] / (2 * math.pi), 3)}],
                      "events": [{"x": round(float(flutter.flutterSpeed), 1), "label": "Flutter"}], "height": 260},
        "damping": {"type": "line", "x": rounded(chart_speeds, 0), "xLabel": "Airspeed, m/s", "yLabel": "Damping ratio", "digits": 3, "xDigits": 0,
                    "series": [{"name": "Bending mode", "y": rounded(damping[keep, 0], 4)}, {"name": "Twisting mode", "y": rounded(damping[keep, 1], 4)}],
                    "references": [{"y": 0, "label": "Unstable below this line"}],
                    "events": [{"x": round(float(flutter.flutterSpeed), 1), "label": "Flutter"}], "height": 260},
        "growth": {"type": "line", "x": rounded(control_speeds[shown], 1), "xLabel": "Airspeed, m/s", "yLabel": "Growth rate of the least stable mode, 1/s", "digits": 2, "xDigits": 1,
                   "series": [{"name": "Without control", "y": rounded(np.atleast_1d(control.openGrowth)[shown], 3)},
                              {"name": "With the fixed LQR gain", "y": rounded(np.atleast_1d(control.closedGrowth)[shown], 3)}],
                   "references": [{"y": 0, "label": "Unstable above this line"}], "yRange": [-12, 6], "yTicks": [-12, -8, -4, 0, 4], "height": 280},
        "reversal": {"type": "line", "x": rounded(reversal_speeds, 0), "xLabel": "Airspeed, m/s", "yLabel": "Steady lift per degree of flap, kN/m", "digits": 2, "xDigits": 0,
                     "series": [{"name": "Lift from a steady flap deflection", "y": rounded(flap_lift * math.pi / 180 / 1000, 3)}],
                     "references": [{"y": 0, "label": "Flap reversal"}],
                     "events": [{"x": round(float(control.stableTo), 1), "label": "Controller's limit"}], "height": 260},
        "margins": {"type": "table", "columns": ["Measure", "Value"],
                    "rows": [["Design speed", f"{numbers['designSpeed']} m/s"], ["Loop gain may fall to", f"{numbers['lowerGain']} times the design gain"],
                             ["Loop gain may rise to more than", f"{numbers['upperGain']} times the design gain"],
                             ["Phase margin", f"{numbers['phaseMargin']}°"], ["Crossover frequency", f"{numbers['crossoverHz']} Hz"],
                             ["Extra delay the loop tolerates", f"{numbers['delayMs']} ms"]]},
        "recovery": {"type": "line", "markers": True, "logY": True, "x": rounded(factors * flutter.flutterSpeed, 1),
                     "xDomain": [10 * math.floor(factors[0] * flutter.flutterSpeed / 10), 10 * math.ceil(factors[-1] * flutter.flutterSpeed / 10)],
                     "xLabel": "Airspeed, m/s", "yLabel": "Largest recoverable tilt, degrees", "digits": 3, "xDigits": 0,
                     "series": [{"name": "With the actuator's rate limit", "y": rounded(np.where(recoverable > 0, recoverable, np.nan), 4)}],
                     "events": [{"x": round(float(flutter.flutterSpeed), 1), "label": "Flutter"}], "height": 280},
        "examples": {"type": "line", "x": rounded(time, 2), "xLabel": "Time, s", "yLabel": "Pitch, degrees", "digits": 2,
                     "series": [{"name": f"Without control, {numbers['exampleDeg']}°", "y": rounded(pad(traces["open"]), 3)},
                                {"name": f"Unlimited actuator, {numbers['exampleDeg']}°", "y": rounded(pad(traces["unlimited"]), 3)},
                                {"name": f"Rate-limited actuator, {numbers['exampleDeg']}°", "y": rounded(pad(traces["limited"]), 3)}],
                     "yRange": [-PLOT_LIMIT_DEG, PLOT_LIMIT_DEG], "yTicks": [-10, -5, 0, 5, 10], "xDomain": [0, 2], "height": 280},
    }

    wing_values, wing_charts, wing_view = wing_numbers(load)
    numbers.update(wing_values)
    charts.update(wing_charts)
    template = json.loads(Path("docs/page.template.json").read_text())
    for result in template["results"]:
        result["chart"] = charts[result["chart"].lstrip("@")]
    content = fill(template, numbers)

    params = plain(p)
    check = []
    for name in ("edge", "open"):
        run = runs[name]
        stride = round(0.02 / (run.time[1] - run.time[0]))
        state = np.atleast_2d(run.state)
        check.append({"name": name, "pitch": float(state[0, 1]), "speed": float(run.speed), "controlled": name == "edge", "limited": name == "edge",
                      "time": rounded(run.time[::stride], 3), "alpha": [float(f"{v:.8g}") for v in state[::stride, 1]]})
    data = {
        "content": content,
        "parameters": {key: params[key] for key in ("air", "section", "flap", "actuator", "aero", "control", "sim")},
        "gain": rounded(np.atleast_1d(control.gain), 10),
        "flutterSpeed": round(float(flutter.flutterSpeed), 3), "stableTo": round(float(control.stableTo), 3), "stableFrom": round(float(control.stableFrom), 3),
        "designSpeed": round(float(control.designSpeed), 3), "drawScale": DRAW_SCALE, "breakDeg": BREAK_DEG,
        "growth": {"speeds": rounded(control_speeds[shown], 1), "open": rounded(np.atleast_1d(control.openGrowth)[shown], 3), "closed": rounded(np.atleast_1d(control.closedGrowth)[shown], 3)},
        "recovery": {"speeds": rounded(factors * flutter.flutterSpeed, 2), "degrees": rounded(recoverable, 4)},
        "check": check,
        "wingView": wing_view,
    }
    target = Path(site_folder) / "data" / "flutter.json"
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(json.dumps(data, separators=(",", ":"), ensure_ascii=False) + "\n")

    registry = json.loads(Path(registry_path).read_text())
    entry = next(project for project in registry["projects"] if project["slug"] == SLUG)
    entry.update({"summary": content["summary"], "coverAlt": content["coverAlt"], "tools": ["MATLAB"]})
    Path(registry_path).write_text(json.dumps(registry, indent=2, ensure_ascii=False) + "\n")

    Path("README.md").write_text(fill(Path("docs/README.template.md").read_text(), numbers))
    print(f"wrote {target} ({target.stat().st_size // 1024} KB) and README.md, and updated {SLUG} in {registry_path}")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
