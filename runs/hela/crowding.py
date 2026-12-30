"""A conditional density response in the protein and RNA production program.

Development data: doi 10.1038/s42003-026-10272-2, Fig 6b. HeLa untreated,
IncuCyte object counts as % of starting signal. The population at which
net synthesis stops is expressed relative to this inoculum. A different
initial seeding fraction requires a different multiple. Image segmentation,
nutrient use, cell-cycle timing and contact inhibition are not separable
with these data. See calibration/hela/{density_release,density_transfer}.py.
"""

from dataclasses import dataclass
import math

import numpy as np


@dataclass(frozen=True)
class Limit:
    # Carrying ratio = count at arrest / nominal initial count. Larger
    # values give more room, None means a constant growth request.
    carrying_ratio: float | None = None
    basal_fraction: float = 1.0

    def __post_init__(self):
        if not (0.0 <= self.basal_fraction <= 1.0) or (
            self.carrying_ratio is not None
            and (not math.isfinite(self.carrying_ratio) or self.carrying_ratio <= 0.0)
        ):
            raise ValueError("Specify a positive carrying ratio and basal fraction between 0 and 1")

    @classmethod
    def from_net(cls, rate_h, reference_h, loss=None, *, carrying_ratio=None):
        """Infer a gross request from a fed *net* log count slope.

        Exponential live counts obey d log(N)/dt = birth - loss. Restore
        only the baseline loss when mapping an observed net rate onto
        protein synthesis. A challenge-specific additional hazard is not
        compensated. A count series of uncertain viability, or a different
        culture's PI loss, makes this a sensitivity assumption disjoint
        from any initial-state or nutrient correction.
        """
        if not (math.isfinite(rate_h) and math.isfinite(reference_h) and reference_h > 0.0):
            raise ValueError("Specify a finite net rate and positive reference growth")
        gross = rate_h + (loss.basal_h if loss is not None else 0.0)
        if not 0.0 <= gross <= reference_h:
            raise ValueError("Net growth and basal loss imply a rate outside the reference range")
        return cls(carrying_ratio=carrying_ratio, basal_fraction=gross / reference_h)

    def requested(self, population, growth):
        room = (
            1.0 if self.carrying_ratio is None else max(0.0, 1.0 - population / self.carrying_ratio)
        )
        return self.basal_fraction * room * growth


def regulate(program, gate, population, transcription, loading, nutrient=1.0):
    """Reduce growth-directed transcription and initiation before allocation.

    At requested rate g, a steady protein stock needs k_loss + g. Solve
    for each reference ribosome occupancy and compensate for the predicted
    change in *free* particles and *vacant* templates. Actual initiation
    still depends on actual free particles, actual mRNA and vacant sites.
    No cell count or rate is clamped. Committed ribosomes can run off, a
    changed protein mixture can continue to evolve and ATP can restrict
    further completions. Mitochondrial translation uses the same request.
    """
    if gate is None and nutrient == 1.0:
        return program.c.growth, transcription, loading
    b = program
    g = nutrient * (gate.requested(population, b.c.growth) if gate else b.c.growth)
    relative = (b.intrinsic + g) / b.reference_birth
    occupied = b.occupied * relative
    target_free = b.particles - occupied.sum()
    vacancy = b.capacity - occupied
    if target_free <= 0 or (vacancy <= 0).any():
        raise ValueError("Requested density-dependent protein output exceeds translation capacity")
    desired = relative * (b.velocity + g + b.intrinsic[b.r])
    usual = b.load * b.aim
    multiplier = np.divide(desired, usual, out=np.ones_like(usual), where=usual > 0)
    initiation = loading * multiplier * (b.free / target_free) * (b.vacant / vacancy)
    m = b.messages
    production = np.divide(
        m.loss + g,
        m.birth_per_reference_h,
        out=np.ones_like(m.loss),
        where=m.birth_per_reference_h > 0,
    )
    return g, transcription * production, initiation
