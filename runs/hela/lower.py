"""Three-carbon reactions with finite intermediate pools in the HeLa projection.

Reuse SC03's GAPDH and PGK1 stocks (l10_gapdh), the common free pyridine
pool, PKM chains, cytosolic ATP and ADP. Cytosolic inorganic phosphate,
Mg and protons are buffered. Time in seconds here. Rates fmol/cell/s,
apparent concentrations mM, equilibrium constants stated in those units.

Model reduction: aldolase and triose isomerase are fast relative to net
flow. FBP, GAP and DHAP share one *carbon-equivalent* state. The trioses
are proportional to sqrt(FBP). Likewise 3PG, 2PG and PEP partition a
single C3 pool at fixed ratios. This absorbs the capacities of ALDO/TPI
and PGAM/ENO and precludes predictions of their inhibition. No additional
untracked carbon or ATP source. The explicit bisphosphoglycerate can build
up when PGK1 availability falls. A perturbation can change substrate and
flux differently.

Measurements and modeling sources:
* Jin et al. doi:10.1074/jbc.RA119.012312 Fig 2D, Table 2. Recombinant
  human PGK Michaelis scales and HeLa control extract activities.
* Choe et al. doi:10.1016/j.bpj.2025.03.037 Data S1, Tables S8, S9,
  S12. HeLa whole-cell trioses and fitted kinetic and thermodynamic scales.
  The reversible convenience laws below are reduced hypotheses, not the
  fitted multisite and allosteric equations from that paper.
"""

from dataclasses import dataclass
from math import isfinite, sqrt

import numpy as np
from scipy.optimize import brentq


@dataclass(frozen=True)
class Parameters:
    # Whole-cell extract concentrations are used as effective pools.
    # Choe 25 mM glucose DMEM. No direct 1,3-BPG measurement.
    gap_mM: float = 0.09285549325
    dhap_mM: float = 0.635028933
    # Jin HeLa control, RPMI, Table 1. See sensitivity to Choe's much
    # larger downstream 3PG and smaller PEP pool in the calibration.
    pg3_mM: float = 0.28
    pg2_mM: float = 0.09
    pep_mM: float = 0.10
    # Buffered cytosolic free phosphate, 1.5 mM in Jin Eq 1.
    pi_mM: float = 1.5
    # Uncorrected GAP total (aldehyde + diol), Choe Table S8.
    gap_K: float = 0.059
    nad_K: float = 0.078
    pi_K: float = 1.5
    bpg_back_K: float = 0.00082
    nadh_K: float = 0.012
    gap_equilibrium: float = 0.002  # 2 / M for total GAP, converted to /mM
    # S9 effective scales in mM. Use the independent Jin recombinant
    # human binding scales for the alternate PGK law.
    bpg_K: float = 0.003
    adp_K: float = 0.042
    pg3_K: float = 0.660
    atp_K: float = 0.580
    pgk_equilibrium: float = 2000.0
    # S12 PKM2 active-state values, applied to pooled HeLa PKM sites.
    pep_K: float = 0.150
    pk_adp_K: float = 0.320
    pyruvate_K: float = 1.8
    pk_atp_K: float = 0.94
    pk_equilibrium: float = 20000.0
    # Jin Table 2 control, 14789.9 ± 863.7 nmol/min/mg protein.
    # Intracellularly effective fraction of assayed capacity is unknown.
    pgk_nmol_min_mg: float = 14789.9
    pgk_fraction: float = 1.0

    def __post_init__(self):
        if not all(isfinite(v) and v > 0.0 for v in vars(self).values()) or self.pgk_fraction > 1.0:
            raise ValueError(
                "Positive kinetic values, substrate pools and valid PGK fraction required"
            )


def pgk_drive(b, d, r, t, p):
    """1,3-BPG + ADP ⇄ 3PG + ATP. Dimensionless net per active site."""
    return (b * d - r * t / p.pgk_equilibrium) / (
        (p.bpg_K * (1.0 + r / p.pg3_K) + b) * (p.adp_K * (1.0 + t / p.atp_K) + d)
    )


def gap_drive(g, n, b, h, p):
    """GAP + NAD+ + Pi ⇄ 1,3-BPG + NADH, with buffered Pi."""
    return (g * n * p.pi_mM - b * h / p.gap_equilibrium) / (
        (p.gap_K * (1.0 + b / p.bpg_back_K) + g)
        * (p.nad_K * (1.0 + h / p.nadh_K) + n)
        * (p.pi_K + p.pi_mM)
    )


def pk_drive(e, d, y, t, p):
    """PEP + ADP ⇄ pyruvate + ATP."""
    return (e * d - y * t / p.pk_equilibrium) / (
        (p.pep_K * (1.0 + y / p.pyruvate_K) + e) * (p.pk_adp_K * (1.0 + t / p.pk_atp_K) + d)
    )


@dataclass(frozen=True)
class Pools:
    fbp: float
    gap: float
    dhap: float
    bpg: float
    pg3: float
    pg2: float
    pep: float


@dataclass(frozen=True)
class Flux:
    gap: float
    pgk: float
    pk: float

    @property
    def ATP(self):
        return self.pgk + self.pk


class Model:
    """Condition on the fed carbon flux once, never after intervention."""

    def __init__(self, p, met):
        self.p = p
        self.pl = met.cell_pl
        self.adenine_pl = met.cell_pl * (1.0 - met.base.parameters.matrix_volume_fraction)
        self.reference = met.base.initial
        self.full = 2.0 * met.pfk_ref
        self.f0 = self.reference.phosphorylated_glucose
        self.triose = (p.gap_mM + p.dhap_mM) * self.pl
        self.equivalent = self.f0 + self.triose * 0.5
        self.downstream = (p.pg3_mM + p.pg2_mM + p.pep_mM) * self.pl
        t, d = self.nucleotides(self.reference)
        self.pgk_v = p.pgk_nmol_min_mg * 0.25 / 60.0 * p.pgk_fraction

        # Solve for the reference substrate needed by the occupied PGK1
        # pool. Reject the assumption if even saturation cannot supply it.
        def balance(b):
            return self.pgk_v * pgk_drive(b, d, p.pg3_mM, t, p) - self.full

        if balance(100.0) <= 0.0:
            raise ValueError("Insufficient PGK capacity for the prescribed basal flux")
        self.b0 = brentq(balance, 0.0, 100.0, xtol=1.0e-15)
        g = gap_drive(p.gap_mM, met.p.nad_uM * 0.001, self.b0, met.h_ref * 0.001, p)
        k = pk_drive(p.pep_mM, d, self.reference.pyruvate / self.pl, t, p)
        if min(g, k) <= 0.0:
            raise ValueError("Proposed reference pools do not drive the stipulated forward flux")
        # Current GAPDH and PKM abundance determine capacity relative to
        # the control. These inferred scales are not independent Vmax data.
        self.gap_v = self.full / g
        self.pk_v = self.full / k

    def initial(self):
        return np.array((self.b0 * self.pl, self.downstream))

    def nucleotides(self, e):
        return max(0.0, e.cyt_atp) / self.adenine_pl, max(0.0, e.cyt_adp) / self.adenine_pl

    def speciate(self, energy, state):
        """Invert 2S = 2F + (GAP0+DHAP0) sqrt(F/F0) without cancellation."""
        p = self.p
        c = max(0.0, energy.phosphorylated_glucose)
        r = 4.0 * c / (self.triose + sqrt(self.triose**2 + 16.0 * self.f0 * c))
        b = max(0.0, state[0])
        x = max(0.0, state[1]) / self.downstream
        return Pools(
            self.f0 * r * r,
            self.pl * p.gap_mM * r,
            self.pl * p.dhap_mM * r,
            b,
            self.pl * p.pg3_mM * x,
            self.pl * p.pg2_mM * x,
            self.pl * p.pep_mM * x,
        )

    def flux(self, forms, e, nad_uM, nadh_uM, scale_gap, scale_pgk, scale_pk):
        p = self.p
        t, d = self.nucleotides(e)
        b = forms.bpg / self.pl
        return Flux(
            self.gap_v
            * scale_gap
            * gap_drive(forms.gap / self.pl, nad_uM * 0.001, b, nadh_uM * 0.001, p),
            self.pgk_v * scale_pgk * pgk_drive(b, d, forms.pg3 / self.pl, t, p),
            self.pk_v
            * scale_pk
            * pk_drive(forms.pep / self.pl, d, max(0.0, e.pyruvate) / self.pl, t, p),
        )


def derivative(stock, f, growth):
    """Additional states in fmol/cell, derivatives per hour."""
    return 3600.0 * np.array((f.gap - f.pgk, f.pgk - f.pk)) - growth * stock


def storage_response(cfg, *, effectors=False):
    """Use a finite PGK pool with upstream intermediate storage.

    Retrospective Jin et al. 2020, doi:10.1074/jbc.RA119.012312.
    At 8 mM glucose Table 1 siPGK1/NC, removing the previously assumed
    FBP feedback and using 1/10 of HeLa lysate PGK activity gave a lower
    pool-ratio error without an additional penalty for net flux. This
    fraction is not measured. Using the recombinant Kms instead shifts the
    estimate substantially. AMP/ADP regulation is a separate sensitivity,
    since it made little difference to this particular comparison.
    """
    from dataclasses import replace

    if cfg.metabolism is None:
        raise ValueError("Upstream storage requires glycolysis")
    return replace(
        cfg,
        metabolism=replace(
            cfg.metabolism, pfk_product_feedback=0.0, pfkp_response=float(effectors)
        ),
        lower_path=replace(cfg.lower_path or Parameters(), pgk_fraction=0.10),
    )
