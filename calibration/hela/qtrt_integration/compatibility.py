"""Necessary His/Asn constraints for any shared TGT trajectory.

See requirements.md. No optimization of cell parameters. This is an outer
bound on what a common, arbitrarily time-varying access rate could do.
"""

from dataclasses import dataclass
from math import exp, inf, isfinite, log
from pathlib import Path
import sys

from ..measures import read, write


@dataclass(frozen=True)
class Interval:
    dose: int
    start: float
    end: float
    his: tuple[float, float]
    asn: tuple[float, float]
    loss: float

    @property
    def name(self):
        return f"{self.dose} nM {self.start:g}–{self.end:g} h"


def exposure(pair, allowance, loss_low, loss_high):
    """Limits on w_i∫z with positive exchange and integrated renewal D.

    Renewal before exchange maximizes the final modified fraction.
    Putting all renewal after exchange minimizes it. Allow each species
    its own most favorable endpoints, ordering and D in the permitted
    range. This relaxation can only widen the compatible interval.
    """
    x, y = pair
    p, q = max(0, x - allowance), min(1, x + allowance)
    r, s = max(0, y - allowance), min(1, y + allowance)
    lower = max(0, log((1 - exp(-loss_low) * q) / (1 - r))) if q < 1 or loss_low > 0 else 0
    remainder = 1 - exp(loss_high) * s
    if remainder > 1 - p:
        return None
    upper = log((1 - p) / remainder) if remainder > 0 else inf
    return lower, upper


def feasible(row, allowance, relax):
    losses = (0, 2 * row.loss) if relax else (row.loss, row.loss)
    his, asn = (exposure(pair, allowance, *losses) for pair in (row.his, row.asn))
    if his is None or asn is None:
        return his, asn, None
    # Both curves have the same nonnegative integrated driver.
    lo = his[0] / asn[1] if asn[1] > 0 else (inf if his[0] > 0 else 0)
    hi = his[1] / asn[0] if asn[0] > 0 else inf
    return his, asn, (lo, hi)


def compatible(bounds, ratio):
    return bounds is not None and bounds[0] <= ratio <= bounds[1]


def threshold(intervals, relax, ratio=None):
    """Smallest uniform freedom in fraction units for the necessary condition.

    Adjacent readings may move independently even for a shared observation.
    A true common trajectory may require a larger allowance.
    """

    def possible(width):
        lower, upper = (ratio, ratio) if ratio is not None else (0, inf)
        for r in intervals:
            _, _, pair = feasible(r, width, relax)
            if pair is None:
                return False
            lower, upper = max(lower, pair[0]), min(upper, pair[1])
            if lower > upper or lower == inf or upper == 0:
                return False
        return True

    if possible(0):
        return 0.0
    a, b = 0.0, 0.5
    if not possible(b):
        raise ValueError("The broadest interval should allow zero exchange")
    for _ in range(48):
        m = (a + b) * 0.5
        if possible(m):
            b = m
        else:
            a = m
    return b


def limits(intervals, relax, ratio, width):
    pairs = [(r, feasible(r, width, relax)[2]) for r in intervals]
    eligible = [(r, bounds) for r, bounds in pairs if bounds is not None]
    lower = max(eligible, key=lambda x: x[1][0])
    upper = min(eligible, key=lambda x: x[1][1])
    return dict(
        intervals=len(intervals),
        too_fast_decline=len(pairs) - len(eligible),
        fixed_ratio_conflicts=sum(not compatible(b, ratio) for _, b in eligible),
        lower_bound=lower[1][0],
        lower_from=lower[0].name,
        upper_bound=upper[1][1] if isfinite(upper[1][1]) else None,
        upper_from=upper[0].name if isfinite(upper[1][1]) else None,
        disjoint_even_without_declines=lower[1][0] > upper[1][1],
        min_allowance_any_fixed_ratio=threshold(intervals, relax),
        min_allowance_model_ratio=threshold(intervals, relax, ratio),
    )


def derive(path, output):
    import json

    pars = json.loads((path / "parameters.json").read_text())
    pulse = pars["profile"]
    if pulse["accessible"][:2] != [1, 1]:
        raise ValueError("His and Asn require full access")
    ratio = pulse["weights"][0] / pulse["weights"][1]
    reading = pars["observed_zhang"]["reading_halfwidth"]
    points = {
        (float(r["dose"]), float(r["time_h"]), r["species"]): r
        for r in read(path / "observations.csv")
        if r["variant"] == "direct" and r["key"] == "q_joint"
    }
    intervals = {"observed": [], "predicted": []}
    for r in read(path / "joint_capacity.csv"):
        if r["variant"] != "direct":
            continue
        dose = int(r["dose_nM"])
        a, b = float(r["start_h"]), float(r["end_h"])
        for name in intervals:
            start_end = [
                tuple(float(points[dose, t, g][name]) for t in (a, b)) for g in ("His", "Asn")
            ]
            intervals[name].append(Interval(dose, a, b, *start_end, float(r["renewal_integral"])))
    out = []
    for source, periods in intervals.items():
        for relax in (False, True):
            for row in periods:
                ih, ia, b = feasible(row, reading, relax)
                d = dict(
                    source=source,
                    dose_nM=row.dose,
                    start_h=row.start,
                    end_h=row.end,
                    renewal="0_to_twice" if relax else "modeled",
                    loss=row.loss,
                    reading=reading,
                    his_start=row.his[0],
                    his_end=row.his[1],
                    asn_start=row.asn[0],
                    asn_end=row.asn[1],
                )
                for label, bound in (("His", ih), ("Asn", ia), ("ratio", b)):
                    d[label + "_min"] = (
                        bound[0] if bound is not None and isfinite(bound[0]) else None
                    )
                    d[label + "_max"] = (
                        bound[1] if bound is not None and isfinite(bound[1]) else None
                    )
                    d[label + "_upper_unbounded"] = bool(
                        bound is not None and not isfinite(bound[1])
                    )
                d.update(
                    model_ratio=ratio,
                    His_decline_too_fast=ih is None,
                    Asn_decline_too_fast=ia is None,
                    result="decline"
                    if b is None
                    else "compatible"
                    if compatible(b, ratio)
                    else "ratio",
                )
                out.append(d)
    summary = []
    for source, periods in intervals.items():
        for dose in [10, 1000, None]:
            for mask in ("all", "post_dose", "both_rising"):
                data = [r for r in periods if dose is None or r.dose == dose]
                if mask == "post_dose":
                    data = [r for r in data if r.start > 0]
                if mask == "both_rising":
                    data = [r for r in data if r.his[1] > r.his[0] and r.asn[1] > r.asn[0]]
                for relax in (False, True):
                    summary.append(
                        dict(
                            source=source,
                            dose_nM=dose or "both",
                            mask=mask,
                            renewal="0_to_twice" if relax else "modeled",
                            model_ratio=ratio,
                            reading=reading,
                            **limits(data, relax, ratio, reading),
                        )
                    )
    write(output / "relative_exposure.csv", out)
    write(output / "selectivity.csv", summary)


if __name__ == "__main__":
    derive(Path(sys.argv[1]), Path(sys.argv[2]))
