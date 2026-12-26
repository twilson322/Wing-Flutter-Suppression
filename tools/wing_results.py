"""Numbers, charts and the wing view for the whole-wing studies (Parts 2 and 3) of the flutter page."""

import math
import sys
from types import SimpleNamespace

import numpy as np

VIEW_STEP_S = 0.01
VIEW_LIMIT_M = 0.9


def rounded(values, digits):
    return [None if not math.isfinite(v) else round(float(v), digits) for v in np.ravel(values)]


def first_unsettled(speeds, values, cap):
    limited = np.flatnonzero(np.asarray(values) < 0.99 * cap)
    return int(speeds[limited[0]]) if limited.size else None


def share(bins, values):
    return 100 * np.histogram(values, bins=bins)[0] / len(values)


def load_wing_results(load):
    span, output, gust, freeplay, monte = (
        load(f"study_{name}.mat") for name in ("span", "output", "gust", "freeplay", "monteCarlo")
    )
    settings = span.parameters
    published = settings.span
    cycling = np.asarray(freeplay.amplitude_rad) > 0.02 * freeplay.parameters.freeplay.play_rad
    cycle_speeds = np.asarray(freeplay.speeds)
    if np.any(cycling[cycle_speeds < span.flutterSpeed]):
        sys.exit("freeplay now causes limit cycles below the flutter speed; update the text")
    opened = np.asarray(monte.openSpeed)
    closed = np.asarray(monte.closedSpeed)
    if np.any(closed <= opened):
        sys.exit("the controller now lowers some wings' flutter speed; update the text")
    recover_speeds = np.asarray(gust.speeds)
    recover = np.asarray(gust.recoverableGust_mps)
    return SimpleNamespace(
        span=span,
        output=output,
        gust=gust,
        freeplay=freeplay,
        settings=settings,
        published=published,
        cycling=cycling,
        cycle_speeds=cycle_speeds,
        opened=opened,
        closed=closed,
        recover_speeds=recover_speeds,
        recover=recover,
    )


def wing_table_table(numbers):
    return {
        "type": "table",
        "columns": ["Whole wing, no control", "My model", "Published"],
        "rows": [
            [
                "Flutter speed",
                f"{numbers['wingFlutter']} m/s",
                f"{numbers['publishedFlutter']} m/s",
            ],
            [
                "Flutter frequency",
                f"{numbers['wingFlutterRad']} rad/s",
                f"{numbers['publishedFlutterRad']} rad/s",
            ],
        ],
    }


def wing_damping_chart(results):
    speeds = np.asarray(results.span.speeds)
    shown = speeds >= 40
    return {
        "type": "line",
        "x": rounded(speeds[shown], 0),
        "xLabel": "Airspeed, m/s",
        "yLabel": "Damping, below 0 the vibration grows",
        "digits": 3,
        "xDigits": 0,
        "series": [
            {
                "name": "First mode, bending",
                "y": rounded(np.asarray(results.span.modeDamping)[shown, 0], 4),
            },
            {
                "name": "Second mode, twisting",
                "y": rounded(np.asarray(results.span.modeDamping)[shown, 1], 4),
            },
        ],
        "references": [{"y": 0, "label": "Unstable below this line"}],
        "events": [{"x": round(float(results.span.flutterSpeed), 1), "label": "Flutter"}],
        "height": 260,
    }


def gust_moments_chart(results):
    gradients = np.asarray(results.settings.gust.gradients_m)
    return {
        "type": "line",
        "markers": True,
        "x": rounded(gradients, 0),
        "xTicks": rounded(gradients, 0),
        "xLabel": "Length of the gust, m",
        "yLabel": "Bending at the root, kN m",
        "digits": 0,
        "series": [
            {
                "name": "Without the flap",
                "y": rounded(np.asarray(results.gust.openPeak_Nm) / 1e3, 1),
            },
            {
                "name": "With the flap",
                "y": rounded(np.asarray(results.gust.closedPeak_Nm) / 1e3, 1),
            },
        ],
        "yRange": [0, 200],
        "yTicks": [0, 50, 100, 150, 200],
        "height": 260,
    }


def recover_gust_chart(results):
    return {
        "type": "line",
        "markers": True,
        "x": rounded(results.recover_speeds, 0),
        "xLabel": "Airspeed, m/s",
        "yLabel": "Largest gust it recovers from, m/s",
        "digits": 1,
        "xDigits": 0,
        "series": [{"name": "With the flap", "y": rounded(results.recover, 2)}],
        "events": [
            {"x": round(float(results.span.flutterSpeed), 1), "label": "Flutter without the flap"}
        ],
        "height": 260,
    }


def monte_carlo_chart(results):
    bins = np.arange(100, 242, 4)
    return {
        "type": "line",
        "x": rounded((bins[:-1] + bins[1:]) / 2, 0),
        "xLabel": "Flutter speed, m/s",
        "yLabel": "Share of wings, %",
        "digits": 1,
        "xDigits": 0,
        "series": [
            {"name": "Without the flap", "y": rounded(share(bins, results.opened), 1)},
            {"name": "With the flap", "y": rounded(share(bins, results.closed), 1)},
        ],
        "height": 260,
    }


def wing_numbers_for_text(results):
    ratio = np.asarray(results.gust.closedPeak_Nm) / np.asarray(results.gust.openPeak_Nm)
    worst = float(np.max(results.gust.closedPeak_Nm) / np.max(results.gust.openPeak_Nm))
    play = np.degrees(results.freeplay.parameters.freeplay.play_rad)
    ratio_to_prediction = (
        np.asarray(results.freeplay.amplitude_rad)[results.cycling]
        / np.asarray(results.freeplay.predicted_rad)[results.cycling]
    )
    published_speed = results.published.publishedFlutterSpeed_mps
    speed_by_mesh = np.asarray(results.span.speedByElements)
    return {
        "wingFlutter": f"{results.span.undampedSpeed:.1f}",
        "wingFlutterRad": f"{results.span.undampedFrequency:.1f}",
        "publishedFlutter": f"{results.published.publishedFlutterSpeed_mps:.0f}",
        "publishedFlutterRad": f"{results.published.publishedFlutterFrequency_radps:.1f}",
        "wingFlutterDifference": f"{100 * abs(results.span.undampedSpeed / published_speed - 1):.1f}",
        "wingDampedFlutter": f"{results.span.flutterSpeed:.1f}",
        "wingElements": f"{int(results.published.elements)}",
        "meshChange": f"{100 * abs(speed_by_mesh[-1] / speed_by_mesh[-2] - 1):.2f}",
        "scheduledTop": f"{results.output.scheduledTop:.0f}",
        "fixedTop": f"{results.output.fixedTop:.0f}",
        "scheduledGain": f"{100 * (results.output.scheduledTop / results.span.flutterSpeed - 1):.0f}",
        "outputRate": f"{results.settings.output.rate_Hz:.0f}",
        "fixedDesign": f"{results.settings.output.fixedDesignSpeed_mps:.0f}",
        "gustSpeed": f"{results.settings.gust.speed_mps:.0f}",
        "gustCut": f"{100 * (1 - worst):.0f}",
        "gustCutMin": f"{100 * (1 - ratio.max()):.0f}",
        "gustCutMax": f"{100 * (1 - ratio.min()):.0f}",
        "gustFlap": f"{math.degrees(np.max(results.gust.flapPeak_rad)):.1f}",
        "recoverAt150": f"{results.recover[results.recover_speeds == 150][0]:.0f}",
        "playDeg": f"{play:.1f}",
        "cycleFrom": f"{results.cycle_speeds[results.cycling][0]:.0f}",
        "cycleOverPrediction": f"{100 * (ratio_to_prediction.max() - 1):.0f}",
        "cycleUnderPrediction": f"{100 * (ratio_to_prediction.min() - 1):.0f}",
        "monteDraws": f"{len(results.opened)}",
        "monteClosedLow": f"{np.percentile(results.closed, 5):.0f}",
        "monteEarlyShare": f"{100 * np.mean(results.closed < 150):.0f}",
    }


def wing_numbers(load):
    results = load_wing_results(load)
    numbers = wing_numbers_for_text(results)
    charts = {
        "wingTable": wing_table_table(numbers),
        "wingDamping": wing_damping_chart(results),
        "gustMoments": gust_moments_chart(results),
        "recoverGust": recover_gust_chart(results),
        "monteCarlo": monte_carlo_chart(results),
    }
    view = results.gust.view
    shapes = np.asarray(view.nodeShape)  # stations x (plunge, slope, twist) x modes

    def motion(run):
        time = np.asarray(run.time)
        rows = np.arange(0, len(time), max(1, round(VIEW_STEP_S / (time[1] - time[0]))))
        modes = np.asarray(run.modes)[rows]
        plunge, twist = (modes @ shapes[:, 0, :].T, modes @ shapes[:, 2, :].T)
        broken = np.flatnonzero(np.abs(plunge).max(axis=1) > VIEW_LIMIT_M)
        end = broken[0] if broken.size else len(rows)
        return {
            "broken": bool(broken.size),
            "plunge": [rounded(row[::2], 4) for row in plunge[:end]],
            "twist": [rounded(np.degrees(row[::2]), 2) for row in twist[:end]],
            "flap": rounded(np.degrees(np.asarray(run.flap)[rows][:end]), 2),
        }

    first = view.closed[0]
    time = np.asarray(first.time)
    rows = np.arange(0, len(time), max(1, round(VIEW_STEP_S / (time[1] - time[0]))))
    wing_view = {
        "step": VIEW_STEP_S,
        "stations": rounded(np.asarray(view.nodeY)[::2], 3),
        "semichord": results.settings.section.semichord_m,
        "elasticAxis": results.settings.section.elasticAxis,
        "hinge": results.settings.flap.hinge,
        "flapFrom": results.published.flapFrom,
        "flapTo": results.published.flapTo,
        "cases": [
            {
                "speed": int(view.speeds[k]),
                "peak": round(float(view.peak_mps[k]), 1),
                "gust": rounded(np.asarray(view.closed[k].gust)[rows], 2),
                "open": motion(view.open[k]),
                "closed": motion(view.closed[k]),
            }
            for k in range(len(view.speeds))
        ],
    }
    return numbers, charts, wing_view
