"""Sensitivity of paired MAE differences to observations and figure reading.

No resampling, independent-replicate assumption or refitting. Only widths
explicitly labeled as a reading range enter the envelope. Sample spreads
or SEM never become bounds on an unknown mean.
"""

from collections import defaultdict
from math import log2, fsum
from statistics import mean


def bounds(p, mode):
    """Exact extrema of |model - y| - |reference - y| in the scoring units.

    The difference is monotone (either direction), constant outside the
    interval between predictions. Clipping y to that interval evaluates the
    limiting difference even when a log-scale measurement interval reaches
    zero. It does not impute or rescore any nonpositive observation.
    """
    a, b = p["predicted"], p["reference"]
    transform = log2 if mode == "log2" else float

    def delta(value):
        t = transform(min(max(a, b), max(min(a, b), value)))
        return abs(transform(a) - t) - abs(transform(b) - t)

    x, w = p["observed"], p["halfwidth"]
    return sorted((delta(x - w), delta(x + w)))


def evaluate(score):
    points = [p for p in score["points"] if p["use"]]
    n = len(points)
    diffs = [abs(p["error"]) - abs(p["reference_error"]) for p in points]
    overall = mean(diffs)
    if n != score["n"] or abs(overall - (score["current"] - score["reference"])) > 1e-8 * max(
        1, abs(overall)
    ):
        raise ValueError("Inconsistent point mask or error difference")
    # A single point may be the only sample in its series. Keep the two
    # sensitivity questions separate. Neither is a cross-validated score.
    by_series = defaultdict(list)
    for p, d in zip(points, diffs, strict=True):
        by_series[p["series"]].append(d)
    point_changes = [mean(diffs[:i] + diffs[i + 1 :]) for i in range(n)] if n > 1 else []
    series_changes = [
        (fsum(diffs) - fsum(values)) / (n - len(values))
        for values in by_series.values()
        if len(values) < n
    ]

    def limits(label, values):
        return {
            label + "_min": min(values, default=None),
            label + "_max": max(values, default=None),
        }

    width_ok = score["uncertainty"] == "Reading range" and all(
        p["halfwidth"] is not None for p in points
    )
    sd = [bounds(p, score["mode"]) for p in points] if width_ok else []
    lo = mean(r[0] for r in sd) if sd else None
    hi = mean(r[1] for r in sd) if sd else None
    if width_ok and not lo - 1e-8 <= overall <= hi + 1e-8:
        raise ValueError("Reading envelope does not contain the nominal error difference")
    return dict(
        key=score["key"],
        assay=score["assay"],
        scenario=score["scenario"],
        n=n,
        series=len(by_series),
        mae_change=overall,
        absolute_improvements=sum(d < 0 for d in diffs),
        absolute_deteriorations=sum(d > 0 for d in diffs),
        **limits("omit_point", point_changes),
        **limits("omit_series", series_changes),
        reading_min=lo,
        reading_max=hi,
    )


def summarize(data):
    return [evaluate(v) for v in data["scores"].values()]
