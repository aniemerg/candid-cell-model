"""A fresh-medium response for the two Langgut & Reisser HeLa S3 curves.

doi:10.1093/nar/23.13.2488, Fig. 1a. A nominal extract peak near 2 h
accompanies a rapid first hour of modification followed by slower gains.
The preparation has no measured enzyme-activity or transport time course.
This is a two-interval effective input hypothesis, not a signaling model.

The carrier multiplier is the ratio of the earlier two delivery scenarios
in preparations.py. Apply it to carrier-mediated entry only. It represents
changing activity per available surface carrier. It cannot create carrier
protein or additional substrate. The residual q route is unchanged.
The exchange multiplier makes a fraction of existing assembled TGT
available. Subunit synthesis and loss remain with the shared program.
"""

from dataclasses import dataclass, replace
from math import isfinite

from .preparations import PREPARATIONS

BOOST = PREPARATIONS["early"].kinetics.capacity_scale / PREPARATIONS["late"].kinetics.capacity_scale


@dataclass(frozen=True)
class Response:
    late_tgt: float
    # Rounded reading-based assumption, informed by the 1 h 21% residual.
    early_tgt: float = 0.5
    carrier: float = BOOST
    tgt_h: float = 1.0
    carrier_h: float = 2.0

    def __post_init__(self):
        if (
            not all(isfinite(x) and x >= 0 for x in vars(self).values())
            or max(self.early_tgt, self.late_tgt) > 1.0
        ):
            raise ValueError("Use valid activity fractions, nonnegative carrier gain and times")

    def interval(self, base, elapsed):
        controls = dict(base.activity)
        tgt = self.early_tgt if elapsed < self.tgt_h else self.late_tgt
        k = self.carrier if elapsed < self.carrier_h else 1.0
        for g, scale in (("SLC35F2", k), ("QTRT1", tgt)):
            controls[g] = controls.get(g, 1.0) * scale
        return replace(base, activity=tuple(controls.items()))

    def expose(self, before, hours, *, q_nM=300.0, renew_carbon=True, rtol=2e-7):
        """Apply one dose, then change the permitted activity without refeeding.

        Input hours are elapsed times from the dose. Returned traces carry
        absolute culture time and include switch points. The observation
        at each switch reports the preceding interval.
        """
        times = tuple(float(t) for t in hours)
        if (
            not times
            or not all(isfinite(t) and t >= 0 for t in times)
            or times[-1] <= 0
            or any(a >= b for a, b in zip(times, times[1:]))
        ):
            raise ValueError("Use increasing elapsed hours")
        start = float(before.times[-1])
        base = before.inputs.condition
        stops = sorted({t for t in (self.carrier_h, self.tgt_h, times[-1]) if 0.0 < t <= times[-1]})
        prior = before
        left = 0.0
        for right in stops:
            at = [start + t for t in times if (t > left or left == t == 0.0) and t < right]
            prior = prior.continue_with(
                [*at, start + right],
                self.interval(base, left),
                renew_carbon=renew_carbon and left == 0.0,
                add_q_nM=q_nM if left == 0 else 0.0,
                rtol=rtol,
            )
            yield prior
            left = right
