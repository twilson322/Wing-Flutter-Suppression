"""Numbers, charts and the wing view for the whole-wing studies (Parts 2 and 3) of the flutter page."""
import math
import sys

import numpy as np

VIEW_STEP_S = 0.01
VIEW_LIMIT_M = 0.9


def rounded(values, digits):
    return [None if not math.isfinite(v) else round(float(v), digits) for v in np.ravel(values)]


def first_unsettled(speeds, values, cap):
    limited = np.flatnonzero(np.asarray(values) < 0.99 * cap)
    return int(speeds[limited[0]]) if limited.size else None


def wing_numbers(load):
    span, output, gust, freeplay, monte = (load(f"study_{name}.mat") for name in ("span", "output", "gust", "freeplay", "monteCarlo"))
    p = span.parameters
    published = p.span
    ratio = np.asarray(gust.closedPeak_Nm) / np.asarray(gust.openPeak_Nm)
    gradients = np.asarray(p.gust.gradients_m)
    worst = float(np.max(gust.closedPeak_Nm) / np.max(gust.openPeak_Nm))
    chosen = int(np.argmin(np.abs(np.asarray(output.tipReference_m) - p.output.tipReference_m)))
    margin_speeds = np.asarray(output.marginSpeeds)
    margins = list(np.atleast_1d(output.margins))
    at = lambda speed: margins[int(np.flatnonzero(margin_speeds == speed)[0])]
    play = np.degrees(freeplay.parameters.freeplay.play_rad)
    cycling = np.asarray(freeplay.amplitude_rad) > 0.02 * freeplay.parameters.freeplay.play_rad
    cycle_speeds = np.asarray(freeplay.speeds)
    if np.any(cycling[cycle_speeds < span.flutterSpeed]):
        sys.exit("freeplay now causes limit cycles below the flutter speed; update the text")
    ratio_to_prediction = np.asarray(freeplay.amplitude_rad)[cycling] / np.asarray(freeplay.predicted_rad)[cycling]
    opened, closed = np.asarray(monte.openSpeed), np.asarray(monte.closedSpeed)
    if np.any(closed <= opened):
        sys.exit("the controller now lowers some wings' flutter speed; update the text")
    recover_speeds = np.asarray(gust.speeds)
    recover = np.asarray(gust.recoverableGust_mps)
    past = recover_speeds > span.flutterSpeed

    numbers = {
        "wingFlutter": f"{span.undampedSpeed:.1f}", "wingFlutterRad": f"{span.undampedFrequency:.1f}",
        "publishedFlutter": f"{published.publishedFlutterSpeed_mps:.0f}", "publishedFlutterRad": f"{published.publishedFlutterFrequency_radps:.1f}",
        "wingFlutterDifference": f"{100 * abs(span.undampedSpeed / published.publishedFlutterSpeed_mps - 1):.1f}",
        "wingDampedFlutter": f"{span.flutterSpeed:.1f}", "wingDampingPercent": f"{100 * published.dampingRatio:.1f}",
        "wingElements": f"{int(published.elements)}", "wingModes": f"{int(published.modes)}",
        "meshChange": f"{100 * abs(np.asarray(span.speedByElements)[-1] / np.asarray(span.speedByElements)[-2] - 1):.2f}",
        "wingMode1Hz": f"{np.asarray(span.frequency_radps)[0] / 2 / math.pi:.2f}", "wingMode2Hz": f"{np.asarray(span.frequency_radps)[1] / 2 / math.pi:.2f}",
        "scheduledTop": f"{output.scheduledTop:.0f}", "fixedTop": f"{output.fixedTop:.0f}",
        "scheduledGain": f"{100 * (output.scheduledTop / span.flutterSpeed - 1):.0f}",
        "designModes": f"{int(p.output.designModes)}", "outputRate": f"{p.output.rate_Hz:.0f}",
        "designFrom": f"{margin_speeds[0]:.0f}", "designTo": f"{margin_speeds[-1]:.0f}", "fixedDesign": f"{p.output.fixedDesignSpeed_mps:.0f}",
        "tradeGentleTop": f"{np.asarray(output.sweepTop)[-1]:.0f}", "tradeGentleCut": f"{100 * (1 - np.asarray(output.sweepMomentRatio)[-1]):.0f}",
        "tradeChosenCut": f"{100 * (1 - np.asarray(output.sweepMomentRatio)[chosen]):.0f}",
        "tradeHardTop": f"{np.asarray(output.sweepTop)[0]:.0f}", "tradeHardCut": f"{100 * (1 - np.asarray(output.sweepMomentRatio)[0]):.0f}",
        "margin150Low": f"{at(150).lowerGain:.2f}", "margin150High": f"{at(150).upperGain:.1f}", "margin150Phase": f"{at(150).phase_deg:.0f}",
        "margin170Phase": f"{at(170).phase_deg:.0f}", "margin180Phase": f"{at(180).phase_deg:.0f}",
        "gustSpeed": f"{p.gust.speed_mps:.0f}", "gustCut": f"{100 * (1 - worst):.0f}",
        "gustCutMin": f"{100 * (1 - ratio.max()):.0f}", "gustCutMax": f"{100 * (1 - ratio.min()):.0f}",
        "gustFrom": f"{gradients[0]:.0f}", "gustTo": f"{gradients[-1]:.0f}",
        "gustFlap": f"{math.degrees(np.max(gust.flapPeak_rad)):.1f}",
        "recoverAt150": f"{recover[recover_speeds == 150][0]:.0f}", "recoverLow": f"{recover[past & (recover_speeds <= 175)].min():.1f}",
        "recoverCap": f"{gust.recoverableCap_mps:.0f}", "recoverGradient": f"{gust.recoverableGradient_m:.0f}",
        "playDeg": f"{play:.1f}", "cycleFrom": f"{cycle_speeds[cycling][0]:.0f}",
        "cycleLargest": f"{math.degrees(np.max(np.asarray(freeplay.amplitude_rad)[cycling])):.2f}",
        "cycleOverPrediction": f"{100 * (ratio_to_prediction.max() - 1):.0f}",
        "cycleUnderPrediction": f"{100 * (ratio_to_prediction.min() - 1):.0f}",
        "monteDraws": f"{len(opened)}", "monteOpenLow": f"{np.percentile(opened, 1):.0f}", "monteOpenHigh": f"{np.percentile(opened, 99):.0f}",
        "monteClosedLow": f"{np.percentile(closed, 5):.0f}", "monteEarlyShare": f"{100 * np.mean(closed < 150):.0f}", "monteClosedMin": f"{closed.min():.0f}", "monteClosedMedian": f"{np.median(closed):.0f}",
        "monteSd": f"{100 * monte.parameters.monteCarlo.massSd:.0f}",
    }
    speeds = np.asarray(span.speeds)
    shown = speeds >= 40
    output_speeds = np.asarray(output.speeds)
    # Growth per second from the sampled loop's largest eigenvalue.
    growth = lambda radius: np.log(np.asarray(radius)) * p.output.rate_Hz
    bins = np.arange(100, 242, 4)
    share = lambda values: 100 * np.histogram(values, bins=bins)[0] / len(values)
    example = gust.example
    keep = slice(None, None, 10)
    span_view = np.asarray(example.time)[keep] <= 2
    charts = {
        "wingTable": {"type": "table", "columns": ["Whole wing, no control", "My model", "Published"],
                      "rows": [["Flutter speed", f"{numbers['wingFlutter']} m/s", f"{numbers['publishedFlutter']} m/s"],
                               ["Flutter frequency", f"{numbers['wingFlutterRad']} rad/s", f"{numbers['publishedFlutterRad']} rad/s"]]},
        "wingDamping": {"type": "line", "x": rounded(speeds[shown], 0), "xLabel": "Airspeed, m/s", "yLabel": "Damping ratio", "digits": 3, "xDigits": 0,
                        "series": [{"name": "First mode, bending", "y": rounded(np.asarray(span.modeDamping)[shown, 0], 4)},
                                   {"name": "Second mode, twisting", "y": rounded(np.asarray(span.modeDamping)[shown, 1], 4)}],
                        "references": [{"y": 0, "label": "Unstable below this line"}], "events": [{"x": round(float(span.flutterSpeed), 1), "label": "Flutter"}], "height": 260},
        "tradeoff": {"type": "line", "markers": True, "x": rounded(output.sweepTop, 0), "xLabel": "Highest stable airspeed, m/s", "yLabel": "Cut in peak root bending moment, %", "digits": 0, "xDigits": 0,
                     "series": [{"name": "Controllers from the gentlest to the hardest working", "y": rounded(100 * (1 - np.asarray(output.sweepMomentRatio)), 1)}],
                     "events": [{"x": round(float(np.asarray(output.sweepTop)[chosen]), 0), "label": "Chosen"}], "height": 260},
        "gustMoments": {"type": "line", "markers": True, "x": rounded(gradients, 0), "xTicks": rounded(gradients, 0), "xLabel": "Gust gradient distance, m", "yLabel": "Peak root bending moment, kN m", "digits": 0,
                        "series": [{"name": "Without control", "y": rounded(np.asarray(gust.openPeak_Nm) / 1e3, 1)}, {"name": "With the controller", "y": rounded(np.asarray(gust.closedPeak_Nm) / 1e3, 1)}],
                        "yRange": [0, 200], "yTicks": [0, 50, 100, 150, 200], "height": 260},
        "recoverGust": {"type": "line", "markers": True, "x": rounded(recover_speeds, 0), "xLabel": "Airspeed, m/s", "yLabel": "Largest gust it recovers from, m/s", "digits": 1, "xDigits": 0,
                        "series": [{"name": "With the actuator's limits", "y": rounded(recover, 2)}], "events": [{"x": round(float(span.flutterSpeed), 1), "label": "Flutter without control"}], "height": 260},
        "limitCycle": {"type": "line", "markers": True, "x": rounded(cycle_speeds, 0), "xLabel": "Airspeed, m/s", "yLabel": "Flap oscillation, degrees", "digits": 2, "xDigits": 0,
                       "series": [{"name": "Simulated", "y": rounded(np.degrees(freeplay.amplitude_rad), 3)}, {"name": "Describing-function prediction", "y": rounded(np.degrees(freeplay.predicted_rad), 3)}],
                       "events": [{"x": round(float(span.flutterSpeed), 1), "label": "Flutter without control"}], "height": 260},
        "monteCarlo": {"type": "line", "x": rounded((bins[:-1] + bins[1:]) / 2, 0), "xLabel": "Flutter speed, m/s", "yLabel": "Share of wings, %", "digits": 1, "xDigits": 0,
                       "series": [{"name": "Without control", "y": rounded(share(opened), 1)}, {"name": "With the controller", "y": rounded(share(closed), 1)}], "height": 260},
    }

    view = gust.view
    shapes = np.asarray(view.nodeShape)  # stations x (plunge, slope, twist) x modes

    def motion(run):
        time = np.asarray(run.time)
        rows = np.arange(0, len(time), max(1, round(VIEW_STEP_S / (time[1] - time[0]))))
        modes = np.asarray(run.modes)[rows]
        plunge, twist = modes @ shapes[:, 0, :].T, modes @ shapes[:, 2, :].T
        broken = np.flatnonzero(np.abs(plunge).max(axis=1) > VIEW_LIMIT_M)
        end = broken[0] if broken.size else len(rows)
        # Every other station is enough to draw a smooth wing.
        return {"broken": bool(broken.size), "plunge": [rounded(row[::2], 4) for row in plunge[:end]], "twist": [rounded(np.degrees(row[::2]), 2) for row in twist[:end]],
                "flap": rounded(np.degrees(np.asarray(run.flap)[rows][:end]), 2)}

    first = view.closed[0]
    time = np.asarray(first.time)
    rows = np.arange(0, len(time), max(1, round(VIEW_STEP_S / (time[1] - time[0]))))
    wing_view = {"step": VIEW_STEP_S, "stations": rounded(np.asarray(view.nodeY)[::2], 3), "semichord": p.section.semichord_m, "elasticAxis": p.section.elasticAxis,
                 "hinge": p.flap.hinge, "flapFrom": published.flapFrom, "flapTo": published.flapTo,
                 "cases": [{"speed": int(view.speeds[k]), "peak": round(float(view.peak_mps[k]), 1), "gust": rounded(np.asarray(view.closed[k].gust)[rows], 2),
                            "open": motion(view.open[k]), "closed": motion(view.closed[k])} for k in range(len(view.speeds))]}
    return numbers, charts, wing_view
