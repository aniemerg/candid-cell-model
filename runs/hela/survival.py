"""Exploratory viable-cell loss in nutrient limitation.

The living population controls all exchanges. Removed cells carry their
average intracellular material into an inert sink. No lysis or recycling
is assumed. PI-positive events are retained until clearance. A real medium
change may alter recovery. PI staining cannot distinguish mechanisms of
death, detachment, fragmentation or corpse clearance. See the protocols
in calibration/hela/data/survival.
"""

from dataclasses import dataclass
from math import isfinite, log

# Fig 1 M2 late net drop, doi 10.3390/sci7030105. Rounded count per mL.
# Assignment to loss with arrested proliferation, full exposure and
# quantitative recovery is a hypothesis. Counts are not death assays.
LATE_DROP = log(440000 / 53600) / 24
NAMES = (
    "births_per_seed",
    "removed_per_seed",
    "cleared_per_seed",
    "removed_protein_pg_per_seed",
    "removed_q_pmol",
    "removed_carbon_pmol",
    "removed_gln_pmol",
    "removed_glu_pmol",
)


@dataclass(frozen=True)
class Parameters:
    stress_h: float = LATE_DROP
    basal_h: float = 0.0
    clearance_h: float = 0.0
    power: float = 2.0

    def __post_init__(self):
        if not all(isfinite(v) and v >= 0 for v in vars(self).values()) or self.power < 1:
            raise ValueError("Use nonnegative hazards and a stress exponent of at least one")

    def hazard(self, level):
        # HK occupancy loss has a time scale in adaptation.respond.
        return self.basal_h + self.stress_h * min(1.0, max(0.0, level)) ** self.power

    def derivative(self, state, level, growth, pop, cells, mass_pg, q_pmol, carbon_fmol, fuel):
        h = self.hazard(level)
        scale = h * cells / 1000.0
        return (
            growth * pop,
            h * pop,
            self.clearance_h * max(0.0, state[1] - state[2]),
            h * pop * mass_pg,
            h * q_pmol,
            scale * carbon_fmol,
            scale * fuel[0],
            scale * fuel[1],
        )

    def observe(self, state, level, pop, growth, initial):
        removed, cleared = state[1:3]
        retained = max(0.0, removed - cleared)
        a = dict(zip(NAMES, state, strict=True))
        h = self.hazard(level)
        a.update(
            hazard_h=h,
            net_count_rate_h=growth - h,
            PI_fraction=retained / (retained + pop),
            retained_cells=initial * retained,
            analyzed_events=initial * (retained + pop),
            population_error=1.0 + state[0] - removed - pop,
        )
        return a
