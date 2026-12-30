"""Conditional growth-factor and amino-acid response inputs for the live cell.

The states are activation fractions of live signaling cohorts, not
concentrations or additional protein stocks. Gene expression uses the cell's
RNA and protein balances. EGF is an external reservoir; a value of one denotes 10 ng/mL.
The binding scale, rate constants and response weights below are replaceable
assumptions, not fitted HeLa kinetics.

Kiselev et al. (2015), GSE69822, measured relative RNA in MCF10A after
10 ng/mL EGF. The separate signal-rna-pilot's EGR1 suppression forecast
missed the reserved 40-minute data. Its fitted rates and forecast are not
used here. FOS and JUNB are chosen as plausible immediate-early targets:
doi:10.1038/s41467-022-35230-4 Fig. 4 used HEK293 cells, EGF and ChIP-qPCR
at 30 min to link ERK-dependent NELF-A modification to pause release.
The native l07_elk1 route supplies a complementary FOS promoter mechanism
(PMID 7615093), while l12_dusp1 supplies nuclear ERK2 reset by DUSP1.
The native l07_egfr_mek2 route motivates EGFR adaptor recruitment, RAS and
RAF activation of MEK. Here the representative isoforms are RAF1, MEK1
and ERK2. The RAS-GTP fraction represents a buffered RAS family relay.
KRAS, HRAS and NRAS have protein rows but lack matched frozen transcript
rows, so their gene-specific expression cannot be calibrated here. GRB2,
SOS, phosphatases other than DUSP1, nucleotides, scaffolds and transport
are included in effective rates. No extra protein stocks are made.
The ERK-to-promoter transfer below pools these routes and their cofactors.
PMCID PMC2888034 describes EGF-responsive nuclear DUSPs and feedback
in cell-line experiments. The exact DUSP1 gain is unknown.

PMID 15385533 measured increased ATF4 promoter binding and RNA polymerase
recruitment at human ASNS during amino-acid limitation. The first 2 h
showed a 20-fold change in ATF4 binding. This does not determine a
HeLa binding constant. Use actual available ATF4 to drive an effective
saturating ASNS transcription response. l06_atf4_nfe2l2 uses an assumed
0.01 U midpoint, which has no direct conversion to a normalized chain
amount. The midpoint below is instead an explicit dimensionless assumption.
PMCID PMC509193 demonstrates uORF-dependent preferential ATF4 translation
under eIF2 phosphorylation in mammalian cells. The optional ATF4 loading
factor represents that upstream input. It changes the rate of physical
ribosome starts, which still consume shared ribosome capacity. Global
translation changes during ISR are not inferred from this factor.
"""

from dataclasses import dataclass
from math import isfinite
from typing import ClassVar

import numpy as np

from .turnover import GROWTH_H_INV

# Unique accessions in frozen/abundance/copies.csv.gz and
# frozen/turnover/maintenance.csv.gz. The matching gene symbols occur in
# frozen/transcripts/stocks.csv.gz. EGR1 has an RNA row but no matching
# protein row in this frozen set, so it is outside this promoted group.
GENES = (
    ("ATF4", "P18848"),
    ("ASNS", "P08243"),
    ("FOS", "P01100"),
    ("JUNB", "P17275"),
    ("DUSP1", "P28562"),
    ("EGFR", "P00533"),
    ("RAF1", "P04049"),
    ("MAP2K1", "Q02750"),
    ("MAPK1", "P28482"),
    ("ELK1", "P19419"),
)


@dataclass(frozen=True)
class InductionFlux:
    dstate_h: np.ndarray
    transcription: dict[str, float]
    loading: dict[str, float]
    readouts: dict[str, float]


@dataclass(frozen=True)
class Induction:
    """An interval control; carry the state across changes in stimulus.

    atf4_loading is a selective multiplier of the common ATF4 initiation
    request. One is the reference, zero blocks starts. A caller may replace
    it per interval with the optional flux keyword.
    """

    atf4_loading: float = 1.0
    # Effective first-order rates in h^-1, assumed minute-scale signaling.
    receptor_off_h: float = 12.0
    internalize_h: float = 3.0
    recycle_h: float = 2.0
    ligand_activation_h: float = 24.0
    downstream_off_h: tuple[float, ...] = (15.0, 15.0, 15.0, 12.0, 8.0)
    dusp_fraction: float = 0.5
    asns_half: float = 4.0
    stages: ClassVar[tuple[str, ...]] = (
        "egfr_active", "egfr_internal", "ras_gtp", "raf1_active",
        "mek1_active", "erk2_active", "elk1_active",
    )
    # Assumed reference fractions in the absence of added EGF.
    _rest: ClassVar[tuple[float, ...]] = (0.05, 0.08, 0.10, 0.10, 0.10, 0.10)

    def __post_init__(self):
        rates = (self.receptor_off_h, self.internalize_h, self.recycle_h,
                 self.ligand_activation_h, *self.downstream_off_h)
        if (len(self.downstream_off_h) != 5 or
                any(not isfinite(v) or v <= 0 for v in rates) or
                not isfinite(self.atf4_loading) or self.atf4_loading < 0 or
                not isfinite(self.asns_half) or self.asns_half <= 0 or
                not isfinite(self.dusp_fraction) or not 0 <= self.dusp_fraction <= 1):
            raise ValueError("Invalid induction rates or loading factor")
        if self._internal_rest() + self._rest[0] >= 1:
            raise ValueError("Reference receptor fractions exceed the cohort")

    def _internal_rest(self):
        return self.internalize_h * self._rest[0] / (self.recycle_h + GROWTH_H_INV)

    def initial(self):
        """Balanced no-added-EGF signaling at the reference growth rate."""
        return np.array((self._rest[0], self._internal_rest(), *self._rest[1:]),
                        dtype=float)

    def flux(self, state, *, relative, stimulus, growth_h, atf4_loading=None):
        """Return signaling derivatives and controls for the shared cell.

        relative maps gene names to available chain abundance divided by
        its HeLa reference. Activation fractions multiply these live amounts
        to give catalytic or promoter-binding amounts. DUSP1 removes active
        ERK and ATF4 controls ASNS. Stimulus is nonnegative EGF in units of
        10 ng/mL. All derivatives are per hour. Fixed total signaling
        cohorts absorb basal replacement; growth dilution returns active
        and internal fractions to the available inactive cohort.
        """
        z = np.asarray(state, dtype=float)
        loading = self.atf4_loading if atf4_loading is None else atf4_loading
        if z.shape != (len(self.stages),) or not np.all(np.isfinite(z)):
            raise ValueError("Expected a finite signaling state")
        if any(not isfinite(v) or v < 0 for v in (stimulus, growth_h, loading)):
            raise ValueError("Stimulus, growth and loading must be finite and nonnegative")
        protein = {gene: float(relative[gene]) for gene, _ in GENES}
        if any(not isfinite(v) or v < 0 for v in protein.values()):
            raise ValueError("Available protein ratios must be finite and nonnegative")
        atf4, dusp1 = protein["ATF4"], protein["DUSP1"]

        # Clip only rate inputs for small numerical excursions. The state
        # derivative retains restorative loss at the bounds.
        r, internal, ras, raf, mek, erk, elk = np.clip(z, 0.0, 1.0)
        r0, ras0, raf0, mek0, erk0, elk0 = self._rest
        receptor_baseline = (
            (self.receptor_off_h + self.internalize_h + GROWTH_H_INV) * r0
            / (1.0 - r0 - self._internal_rest())
        )
        receptor_on = receptor_baseline + self.ligand_activation_h * stimulus / (1 + stimulus)
        dr = receptor_on * max(0.0, 1 - r - internal) - (
            self.receptor_off_h + self.internalize_h + growth_h
        ) * r
        di = self.internalize_h * r - (self.recycle_h + growth_h) * internal

        # Each step has a basal input plus activation by the preceding
        # active fraction. Split the reference activation equally between
        # them. This is an assumed allocation, not a measured gain.
        def transition(x, x0, upstream, upstream0, off, actual_off=None):
            base = (off + GROWTH_H_INV) * x0 / (1 - x0)
            on = base * (0.5 + 0.5 * upstream / upstream0)
            loss = off if actual_off is None else actual_off
            return on * (1 - x) - (loss + growth_h) * x

        ras_off, raf_off, mek_off, erk_off, elk_off = self.downstream_off_h
        # A kinase's activity is its live available abundance times the
        # active fraction. These factors do not consume the kinase. When
        # a protein is depleted its catalytic contribution vanishes.
        d_ras = transition(ras, ras0, r * protein["EGFR"], r0, ras_off)
        d_raf = transition(raf, raf0, ras, ras0, raf_off)
        d_mek = transition(mek, mek0, raf * protein["RAF1"], raf0, mek_off)
        erk_loss = erk_off * ((1 - self.dusp_fraction) + self.dusp_fraction * dusp1)
        d_erk = transition(erk, erk0, mek * protein["MAP2K1"], mek0, erk_off, erk_loss)
        d_elk = transition(elk, elk0, erk * protein["MAPK1"], erk0, elk_off)

        # FOS uses ELK occupancy. For JUNB and DUSP1, use nuclear ERK
        # as a proxy for ERK-dependent pause release and other promoter
        # steps. These do not require direct ELK binding. A basal share
        # keeps each control at one in the reference state.
        elk_amount = elk * protein["ELK1"]
        erk_amount = erk * protein["MAPK1"]
        elk_occ = elk_amount / (elk0 + elk_amount)
        erk_occ = erk_amount / (erk0 + erk_amount)
        tx = {gene: 1.0 for gene, _ in GENES}
        tx["FOS"] = 0.25 + 0.75 * elk_occ / 0.5
        for gene in ("JUNB", "DUSP1"):
            tx[gene] = 0.40 + 0.60 * erk_occ / 0.5
        # ATF4 occupancy uses the live available chain, and a basal
        # fraction for transcription supported by other ASNS factors.
        asns_occ = atf4 / (self.asns_half + atf4)
        asns_occ0 = 1 / (self.asns_half + 1)
        tx["ASNS"] = 0.30 + 0.70 * asns_occ / asns_occ0
        loads = {gene: 1.0 for gene, _ in GENES}
        loads["ATF4"] = float(loading)
        return InductionFlux(
            np.array((dr, di, d_ras, d_raf, d_mek, d_erk, d_elk)),
            tx, loads,
            dict(zip(self.stages, map(float, (r, internal, ras, raf, mek, erk, elk))),
                 egfr_activity=float(r * protein["EGFR"]),
                 raf1_activity=float(raf * protein["RAF1"]),
                 mek1_activity=float(mek * protein["MAP2K1"]),
                 erk2_activity=float(erk_amount), elk1_activity=float(elk_amount),
                 asns_occupancy=float(asns_occ), egf_ng_ml=10 * float(stimulus)),
        )
