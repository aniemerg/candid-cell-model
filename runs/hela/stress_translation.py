"""Amino-acid stress control of the shared cytosolic translation program.

The two states are fractions of GCN2 and eIF2 alpha chains, respectively.
All chain amounts come from shared expression. GCN1, PP1, GADD34/CReP,
actin and eIF2B are retained catalysts or partners. No new ribosomes,
charged tRNAs or protein stocks are made here.

Native l12_gcn1 and l01_hri motivate GCN1-dependent GCN2 activation
and ATP-dependent phosphorylation of eIF2 alpha. PMID 36638793 and
PMC1440839 support the mammalian tRNA/kinase response. Uncharged tRNA
and ribosome engagement are represented by the largest relative deficit
in the existing charged pools. Equal accessibility of tRNA families,
the Hill exponent and the activation rates are assumed. Ribosome-specific
stall geometry and other eIF2 kinases are outside this response.

Human eIF2B structures in PMC6601628 support two eIF2 contacts per
decamer. Phospho-eIF2 alpha inhibits exchange. We use independent
equilibrium inhibitory sites with an assumed Kd of 1% of reference
eIF2 alpha, and let only unbound phospho-eIF2 be dephosphorylated.
The translation_factors program already counts the full eIF2B complex.
The extra multiplier here is its available-site fraction and the
unphosphorylated eIF2 fraction, both normalized to the fed reference.

Native l06_ppp1r15a and PMID 25774600 support PP1, PPP1R15A and
G-actin in selective dephosphorylation. PPP1R15B provides a constitutive
alternative. One PP1 catalytic chain, one targeting chain and one
available actin set are used per effective site. The G-actin fraction
of 5% is assumed; all PP1 isoforms compete for these sites. Other PP1
clients and F-actin are buffered. The reaction releases Pi and retains
the catalytic chains.

PMC509193 shows stress-dependent ATF4 reinitiation through its uORFs.
The selective loading response below is an assumed bounded multiplier
on the common loading rate. The actual ATF4 chain still feeds ASNS
transcription through induction.py. PPP1R15A transcription uses the same
kind of saturating ATF4 response, with other stress factors buffered.
No additional expression or translation costs are charged here.

Reference phospho fraction 0.05, uncharged fraction 0.10, kinetic
timescales and the 8-fold selective loading ceiling are scenarios.
The reference phosphorylation coefficient is calibrated to balance
the assumed PP1 dephosphorylation and replacement. The fraction
equations assume newly supplied chains are inactive. State-independent
loss cancels in the quotient. The cell supplies the fractional influx.
"""

from dataclasses import dataclass
import math
from typing import ClassVar

import numpy as np

from .charging import CHARGED, CHARGED_START
from .turnover import GROWTH_H_INV


# ACTB, EIF2S1 and EIF2B subunits already have owners in the shared
# expression program. Their accessions are unchanged.
GENES = (
    ("EIF2AK4", "Q9P2K8"), ("GCN1", "Q92616"),
    ("PPP1R15A", "O75807"), ("PPP1R15B", "Q5SWA1"),
    ("PPP1CA", "P62136"), ("PPP1CB", "P62140"), ("PPP1CC", "P36873"),
)
STAGES = ("gcn2_active_fraction", "eif2_alpha_phospho_fraction")


def charged_fractions(charging_state, charging, asn_state, asparagine):
    """Fractions in the same 18+2 carrier pools used by charging.

    Asparagine's two states are Asp and Asn, respectively. The first
    18 families follow charging.CHARGED. The carrier totals are the
    same quantities used for charging and deacylation.
    """
    n = len(CHARGED)
    charged = np.concatenate((
        np.asarray(charging_state)[CHARGED_START:CHARGED_START + n],
        np.asarray(asn_state)[2:4],
    ))
    total = np.concatenate((charging.total, asparagine.total))
    return np.clip(charged / total, 0., 1.)


def _bound_sites(sites, phospho, kd):
    """One phospho-eIF2 per inhibitory site, with ligand depletion."""
    if sites <= 0 or phospho <= 0:
        return 0.
    total = sites + phospho + kd
    # Stable small root of x² - total*x + sites*phospho = 0.
    return 2. * sites * phospho / (
        total + math.sqrt(max(0., total * total - 4. * sites * phospho)))


@dataclass(frozen=True)
class StressFlux:
    dstate_h: np.ndarray
    loading: float
    atf4_selectivity: float
    transcription: dict
    atp_to_adp_fmol_h: float
    readouts: dict


@dataclass(frozen=True)
class StressTranslation:
    reference_u: dict
    cytosol_pl: float
    reference_growth_h: float = float(GROWTH_H_INV)
    alpha_loss_h: float = 0.
    gcn_loss_h: float = 0.
    reference_atp_mM: float = 1.
    reference_charged_fraction: float = 0.90
    reference_phospho_fraction: float = 0.05
    activation_h: float = 12.
    gcn2_off_h: float = 12.
    pp1_turnover_h: float = 30.
    nonmax_selectivity: float = 8.
    actin_monomer_fraction: float = 0.05

    stages: ClassVar[tuple[str, ...]] = STAGES

    def __post_init__(self):
        if (not all(math.isfinite(x) and x > 0 for x in (
                self.cytosol_pl, self.reference_atp_mM, self.activation_h,
                self.gcn2_off_h, self.pp1_turnover_h, self.nonmax_selectivity))
                or not math.isfinite(self.reference_growth_h) or self.reference_growth_h < 0
                or not 0 < self.reference_charged_fraction < 1
                or not 0 < self.reference_phospho_fraction < 1
                or not 0 < self.actin_monomer_fraction <= 1):
            raise ValueError("Invalid stress reference quantities")
        if any(not math.isfinite(v) or v <= 0 for v in self.reference_u.values()):
            raise ValueError("Positive reference chain amounts required")

    def _signal(self, fractions):
        frac = np.asarray(fractions, dtype=float)
        if frac.ndim != 1 or not len(frac) or not np.all(np.isfinite(frac)):
            raise ValueError("Finite charged-tRNA fractions required")
        score = max(0., float(np.max(1. - np.clip(frac, 0., 1.)))) / (
            1. - self.reference_charged_fraction)
        # At the fed reference the assumed half-response is four times
        # the mean uncharged fraction. Relative deficits above it saturate.
        return score * score / (16. + score * score)

    def _gcn_capacity(self, u):
        kinase = max(0., u["EIF2AK4"])
        return min(1., max(0., u["GCN1"]) / kinase) if kinase else 0.

    def _pp1(self, u):
        core = sum(max(0., u[g]) for g in ("PPP1CA", "PPP1CB", "PPP1CC"))
        targeting = max(0., u["PPP1R15A"]) + max(0., u["PPP1R15B"])
        actin = self.actin_monomer_fraction * max(0., u["ACTB"])
        return min(core, targeting, actin)

    def _partition(self, u, p):
        alpha = max(0., u["EIF2S1"])
        b = min(max(0., u[f"EIF2B{i}"]) / 2. for i in range(1, 6))
        # Each decamer offers two sites. Kd uses U, scaled to the
        # reference alpha amount and bounded away from zero.
        kd = max(1e-15, 0.01 * self.reference_u["EIF2S1"])
        bound = _bound_sites(2. * b, p * alpha, kd)
        free_fraction = max(0., 1. - bound / (2. * b)) if b else 0.
        unbound_p = max(0., p * alpha - bound)
        return alpha, b, bound, free_fraction, unbound_p

    def _gcn_reference(self):
        sig = 1. / 17.
        cap = self._gcn_capacity(self.reference_u)
        return self.activation_h * sig * cap / (
            self.activation_h * sig + self.gcn2_off_h + self.reference_growth_h + self.gcn_loss_h)

    def initial(self):
        return np.array((self._gcn_reference(), self.reference_phospho_fraction))

    def flux(self, state, *, active_u, charged_fractions, atp_mM):
        """Return global loading, ATF4's additional selectivity and costs.

        Multiply all cytosolic starts by loading, then multiply ATF4's
        starts by atf4_selectivity once. Apply transcription controls
        to the existing message owner. ATP cost is per phosphorylation.
        """
        gcn, p = np.clip(np.asarray(state, dtype=float), 0., 1.)
        u = active_u
        sig = self._signal(charged_fractions)
        cap = self._gcn_capacity(u)
        d_gcn = self.activation_h * sig * max(0., cap - gcn) - self.gcn2_off_h * gcn
        alpha, b, bound, free_b, unbound_p = self._partition(u, p)
        ref = self.reference_u
        alpha0, _, _, free_b0, unbound_p0 = self._partition(ref, self.reference_phospho_fraction)
        gcn0 = self._gcn_reference()
        kinase = max(0., u["EIF2AK4"]) * min(gcn, cap)
        atp = max(0., atp_mM)
        atp_sat = atp / (0.2 + atp)
        atp_sat0 = self.reference_atp_mM / (0.2 + self.reference_atp_mM)
        # Reference fluxes balance phosphate exchange and replacement by
        # newly synthesized unphosphorylated alpha.
        phos_ref = (self.pp1_turnover_h * self._pp1(ref) * unbound_p0 / alpha0
                    + (self.reference_growth_h + self.alpha_loss_h) * alpha0 * self.reference_phospho_fraction)
        phos_scale = phos_ref / (
            ref["EIF2AK4"] * gcn0 * (1. - self.reference_phospho_fraction) * atp_sat0)
        # A partial loss of eIF2 alpha reduces substrate availability.
        phosphorylate = phos_scale * kinase * (1. - p) * atp_sat * alpha / alpha0
        dephosphorylate = (self.pp1_turnover_h * self._pp1(u)
                           * unbound_p / alpha if alpha else 0.)
        dp = (phosphorylate - dephosphorylate) / alpha if alpha else 0.
        loading = ((1. - p) / (1. - self.reference_phospho_fraction)
                   * free_b / free_b0)
        # Favor uORF bypass at modest stress. The common loading factor
        # still applies to ATF4, so complete initiation arrest stops it.
        excess = max(0., p - self.reference_phospho_fraction)
        selectivity = 1. + self.nonmax_selectivity * excess / (0.15 + excess)
        atf4 = max(0., u["ATF4"]) / ref["ATF4"]
        r15a_tx = 0.30 + 0.70 * (atf4 / (4. + atf4)) / 0.2
        scale = self.cytosol_pl / 1000.
        return StressFlux(
            np.array((d_gcn, dp)), loading, selectivity, {"PPP1R15A": r15a_tx},
            phosphorylate * scale, {
                "isr_uncharged_signal": sig,
                "isr_gcn2_active_u": kinase,
                "isr_eif2_phospho_u": p * alpha,
                "isr_eif2b_decamer_u": b,
                "isr_eif2b_bound_sites_u": bound,
                "isr_eif2b_free_site_fraction": free_b,
                "isr_pp1_targeted_u": self._pp1(u),
                "isr_phosphorylation_fmol_h": phosphorylate * scale,
                "isr_dephosphorylation_fmol_h": dephosphorylate * scale,
                "isr_loading": loading,
                "isr_atf4_selectivity": selectivity,
            })
