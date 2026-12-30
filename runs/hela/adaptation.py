"""Fast glycolytic reserve and slower nutrient-dependent demand.

These are effective response hypotheses, not measured signaling kinetics.
Use them to examine energy charge and biosynthetic capacity simultaneously.
No new ATP or carbon source is introduced.
"""

from dataclasses import dataclass, replace
from math import isfinite


@dataclass(frozen=True)
class Parameters:
    # Maximum *additional* active capacity relative to the fed reference.
    # Each requires the translated carrier / kinase. The carrier is
    # bidirectional. No extra membrane molecules are created.
    # Hu et al. doi 10.1042/BJ20121829 Fig 5C. HeLa control siRNA,
    # uncoupled respiration ~20 vs basal mitochondrial ~92 pmol O2/min
    # per 50,000 cells. Conditional residual fraction under oligomycin,
    # after subtracting antimycin-insensitive OCR. See data/demand.
    leak: float = 20.0 / 92.0
    carrier: float = 1.0
    phosphorylation: float = 1.0
    # Loss of growth demand after prolonged low cytosolic glucose.
    hours: float = 4.0
    reducible_growth: float = 1.0
    reducible_background: float = 0.5

    def __post_init__(self):
        if not all(isfinite(x) and x >= 0 for x in vars(self).values()) or not self.hours:
            raise ValueError("Require a positive response time and nonnegative coefficients")
        if max(self.reducible_background, self.reducible_growth, self.leak) > 1.0:
            raise ValueError("Reducible fractions must be in [0,1]")


@dataclass(frozen=True)
class Response:
    change_h: float
    transport: float
    hexokinase: float
    growth_fraction: float
    background_fraction: float


def respond(p, level, state, model):
    """Level is the adapted fraction, initialized at zero.

    The time-dependent HeLa SRB response (10.1098/rsob.150108 Fig 3a)
    motivates slow adaptation. Fig 2B in 10.1038/s41467-024-48386-y
    concerns fibroblasts. It cannot supply a HeLa quantitative law.
    Nutrient sensing uses the fed-normalized *loss* of HK glucose
    occupancy. The reference glucose concentration and apparent half-point
    are shared with the HK model, not independently estimated sensors.

    Acute nucleotide-dependent glucose transport is supported by studies
    in erythrocytes and heterologous cells (PMID 6404303, PMC3430470).
    The HeLa stress gain, and allocation of available HK reserve to
    glycolytic compensation, are hypotheses. Preserve the original G6P
    feedback. Cap glucose phosphorylation at the HeLa-NC extract scale
    77.4 nmol/min/mg (Jin, 10.1074/jbc.RA119.012312 Table 2, 250 pg).
    """
    u = min(1.0, max(0.0, level))
    r = model.initial
    t = max(0.0, state.cyt_atp)
    rest = max(0.0, state.cyt_adp) + max(0.0, state.cyt_amp)
    # 1 - (ATP/(ADP+AMP)) / (ATP/(ADP+AMP))_ref, clipped. A reduced
    # ATP/ADP ratio signals need. Actual ATP remains a kinase substrate.
    signal = max(0.0, 1.0 - (t / r.cyt_atp) * (r.cyt_adp + r.cyt_amp) / max(1.0e-12, rest))
    g = max(0.0, state.free_glucose)
    par = model.parameters
    kg = par.hk_glucose_half_mM * par.cell_pl * (1.0 - par.matrix_volume_fraction)
    poor = max(0.0, 1.0 - g / (g + kg) * (r.free_glucose + kg) / r.free_glucose)
    return Response(
        (poor - level) / p.hours,
        1 + p.carrier * signal,
        1 + p.phosphorylation * signal,
        1 - p.reducible_growth * u,
        1 - p.reducible_background * u,
    )


def update(flux, response):
    """Reassign only the background debit, leaving translation explicit."""
    return replace(
        flux,
        base=replace(
            flux.base,
            other_cyt_atp_to_adp=flux.base.other_cyt_atp_to_adp * response.background_fraction,
        ),
    )


def hk_ceiling(catalyst):
    return 0.25 * 77.4 / 60 * catalyst
