"""Optional link from the four tRNA mark fractions to oxidative coupling.

Hayes et al., doi 10.3390/nu12030871 Fig 3C–E, ECACC 93021013, ±1 µM
queuine for 48 h. Oxygen in pmol O2/s per 10^6 harvested cells in MiR05.
The residual after oligomycin and ATP-linked oxygen rates are read from
the figure. Their sum is smaller than the total reported basal rate.
See calibration/hela/data/q_respiration and outputs/q_respiration.

This is a phenomenological interpolation between two preparations. The
four cytosolic tRNA pools report exposure. They are not mitochondrial
substrates here. Neither mitochondrial tRNA occupancy, a change in proton
conductance, membrane potential nor reversal of ATP synthase is measured
by those fractions. There is no independent translation penalty.
"""

from dataclasses import dataclass
from math import isfinite

# In the order q-replete, q-deficient. O2, not oxygen atoms.
BASAL = (44.444, 58.480)
RESIDUAL = (2.713, 5.801)
LINKED = (33.684, 45.263)
MITO = tuple(d + e for d, e in zip(RESIDUAL, LINKED))


@dataclass(frozen=True)
class Response:
    unmarked: float
    residual_fraction: float
    respiratory_scale: float
    ATP_per_O2: float


@dataclass(frozen=True)
class Parameters:
    # Interpolate an effective oxygen capacity as well as the fraction
    # diverted away from ATP production. Holding capacity fixed isolates
    # the second hypothesis. "basal" treats total OCR as mitochondrial.
    scale_capacity: bool = True
    use_total: bool = False
    reference_scale: float = 1.0
    # Nominal NADH-linked yield before loss, 2.5 ATP per oxygen ATOM,
    # Hinkle (2005) PMID 15620362. Transfer to a mixture of substrates
    # is a simplification. No universal mitochondrial efficiency assumed.
    atp_per_atom: float = 2.5
    # Proxies for ratio sensitivity. Values inside [0,1] select an
    # intermediate response, without rescaling the measured tRNAs.
    effect: float = 1.0

    def __post_init__(self):
        if (
            not all(isfinite(x) and x > 0 for x in (self.atp_per_atom, self.reference_scale))
            or not 0 <= self.effect <= 1
        ):
            raise ValueError("Check respiratory yield, scale and response fraction")

    def respond(self, fractions):
        # Total marks include manQ and galQ. Equal weight by tRNA family
        # is assumed and applies even if their absolute stocks differ.
        v = self.effect * min(1.0, max(0.0, 1.0 - sum(fractions) / len(fractions)))
        basis = BASAL if self.use_total else MITO
        r0, r1 = (d / o for d, o in zip(RESIDUAL, basis))
        leak = r0 + v * (r1 - r0)
        gain = 1.0 + v * (basis[1] / basis[0] - 1.0) if self.scale_capacity else 1.0
        return Response(
            v, leak, self.reference_scale * gain, 2.0 * self.atp_per_atom * (1.0 - leak)
        )
