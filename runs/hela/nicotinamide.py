"""Nicotinamide salvage and irreversible NAD use, in fmol/cell and hours.

NAMPT uses NAM + PRPP to make NMN + PPi. In the ATP-assisted mode
represented here it also hydrolyzes one ATP to ADP + Pi. NMNAT1 transfers
the adenylyl group of a separate ATP to NMN, making NAD + PPi. The ATP
adenylate is sequestered in NAD until NAD cleavage and ADP-ribose
hydrolysis return it as AMP. The existing adenylate owner must debit ATP
and credit AMP separately. PRPP, PPi and R5P belong to their shared owners.

PARP1 and SIRT1/2/6 consume oxidized NAD and release NAM. The ADP-ribose
state lumps bound PAR, free ADPR and O-acyl-ADPR after rapid hydrolysis
of protein marks. NUDT5 hydrolysis returns AMP + R5P. Sirtuin products
are approximated as acetyl-ADPR, with rapid deacetylation yielding acetate
at an untracked acetyl-protein boundary. This is a permissive hydrolysis
assumption, especially for persistent PAR. PARG/terminal hydrolases,
other NAD-consuming enzymes and compartment exchange are unresolved.
NADH is never consumed by these reactions. NADK and NADP(H) turnover
remain owned by pentose.py.

Liu et al., https://pmc.ncbi.nlm.nih.gov/articles/PMC5932087/, found
roughly 8 h NAD turnover times across cultured cell lines. We use 1/8 h
as the reference NAD-cleavage hazard, not a measured HeLa flux. The
split between PARP1 and sirtuins is an assumed 50:50 share, with the
sirtuin part split 2:1.6:0.4 among SIRT1/2/6. DNA damage and acylated
substrate availability are folded into the effective active fractions.

Human NAMPT in https://pmc.ncbi.nlm.nih.gov/articles/PMC2657875/ has
ATP-coupled Km(NAM) 5 nM, Km(PRPP) 0.63 µM and apparent ATP half-point
7.4 mM. ATP coupling varies with conditions. The 0.0077/s turnover
at 100 µM NAM and PRPP with ATP is reported in Fig. 5D of
https://pmc.ncbi.nlm.nih.gov/articles/PMC6689970/. The model uses
one ATP hydrolysis per NAMPT event in this regime. NAM substrate inhibition
near 3 µM was observed in the first study. NAD inhibition and the smooth
ATP gate are effective approximations, not a full reversible rate law.

Human NMNAT1 Km(ATP) 43 µM, Km(NMN) 16 µM in the purified assay
https://doi.org/10.1177/2472555219879644. Its 25 µmol/min/mg
specific activity in UniProt Q9HAN9 corresponds to about 13/s at
31.9 kDa. NUDT5 hydrolyzes ADPR to AMP + R5P
(https://pubmed.ncbi.nlm.nih.gov/18462755/). The 0.8/s and 40 µM
NUDT5 scales borrow mouse NudT5 kinetics
(https://www.jbc.org/article/S0021925819714355/pdf).

Reference NAM 1 µM, NMN 5 µM, ADPR equivalents 1 µM, and bath NAM
10 µM are replaceable assumptions. A reversible effective NAM exchange
boundary supplies dilution at reference. Capacity calibration reduces
enzyme activity to the required reference flux when possible. If a
measured-rate capacity is insufficient, the model leaves the deficit
visible instead of increasing the catalytic rate.
"""

from dataclasses import dataclass
import math

import numpy as np


GENES = (("NAMPT", "P43490"), ("NMNAT1", "Q9HAN9"), ("PARP1", "P09874"),
         ("SIRT1", "Q96EB6"), ("SIRT2", "Q8IXJ6"), ("SIRT6", "Q8N6T7"),
         ("NUDT5", "Q9UKK9"))
STAGES = ("nam_fmol", "nmn_fmol", "adpr_equivalent_fmol")
INDEX = {name: i for i, name in enumerate(STAGES)}


def sat(x, half):
    x = max(0., float(x))
    return x / (half + x)


@dataclass(frozen=True)
class NicotinamideFlux:
    dstate_h: np.ndarray
    nad_total_change_fmol_h: float
    prpp_use_fmol_h: float
    r5p_fmol_h: float
    ppi_fmol_h: float
    pi_fmol_h: float
    atp_to_adp_fmol_h: float
    atp_sequestered_fmol_h: float
    amp_recovered_fmol_h: float
    acetate_fmol_h: float
    readouts: dict


class Nicotinamide:
    stages = STAGES
    _weights = (0.50, 0.25, 0.20, 0.05)
    _consumer = ("PARP1", "SIRT1", "SIRT2", "SIRT6")
    _nad_half = (0.040, 0.165, 0.165, 0.165)

    def __init__(self, cytosol_pl, reference_u, reference_nad_fmol, *,
                 reference_atp_mM=3., reference_prpp_mM=.015,
                 reference_nad_mM=.0498, reference_growth_h=math.log(2.)/24.67,
                 bath_nam_mM=.010, reference_nadp_fmol=0.):
        if not all(math.isfinite(x) and x > 0. for x in (
            cytosol_pl, reference_nad_fmol, reference_atp_mM,
            reference_prpp_mM, reference_nad_mM, bath_nam_mM,
        )) or not math.isfinite(reference_growth_h) or reference_growth_h < 0.:
            raise ValueError("Positive reference NAD salvage amounts and substrates required")
        self.vol = cytosol_pl  # 1 mM × 1 pL = 1 fmol
        self.ref_nad = reference_nad_fmol
        self.ref_growth = reference_growth_h
        self.ref_nad_mM = reference_nad_mM
        self.bath_nam_mM = bath_nam_mM
        self.ref = {g: max(0., float(reference_u[g])) for g, _ in GENES}
        if min(self.ref.values()) <= 0.:
            raise ValueError("Positive reference NAD salvage chains required")
        self._initial = self.vol * np.array((.001, .005, .001))
        nam, nmn, adpr = self._initial / self.vol
        # Amount capacities in fmol/h. One catalytic site per competent
        # chain is the assumed assembled dimer/hexamer site convention.
        self.nampt_cap = .0077 * 3600. * self.ref["NAMPT"] * self.vol / 1000.
        self.nmnat_cap = 13. * 3600. * self.ref["NMNAT1"] * self.vol / 1000.
        self.nudt_cap = .8 * 3600. * self.ref["NUDT5"] * self.vol / 1000.
        v1 = self.nampt_cap * self._nam_gate(nam, reference_prpp_mM, reference_atp_mM, reference_nad_mM)
        v2 = self.nmnat_cap * sat(nmn, .016) * sat(reference_atp_mM, .043) / (1. + .002/.1)
        desired_use = self.ref_nad / 8.
        # Reference replacement cannot exceed either enzyme's rate. The
        # same reference flux sets all three independently bounded steps.
        # Growth also removes NADP(H). NADK transfers a preexisting
        # adenylate to replenish it. Include this demand in the NAMPT
        # reference but leave the actual transfer to the NADK owner.
        replace_h = reference_growth_h * (self.ref_nad + reference_nadp_fmol)
        synth = max(0., min(desired_use + replace_h,
                            v1 - reference_growth_h * self._initial[1], v2))
        use = max(0., synth - replace_h)
        self.reference_atp_eq_fmol_h = 3 * synth + reference_growth_h * self._initial[1]
        self.nampt_fraction = min(1., (synth + reference_growth_h * self._initial[1]) / v1) if v1 else 0.
        self.nmnat_fraction = min(1., synth / v2) if v2 else 0.
        self.ref_use = use
        self.consumer_ref = np.array([self._consumer_gate(g, k, reference_nad_mM, nam)
                                      for g, k in zip(self._consumer, self._nad_half, strict=True)])
        nudt_ref = self.nudt_cap * sat(adpr, .040)
        self.nudt_fraction = min(1., max(0., use - reference_growth_h * self._initial[2]) / nudt_ref)
        nam_input = (synth + reference_growth_h * self._initial[1] - use
                     + reference_growth_h * self._initial[0])
        # Exchange is proportional to the concentration difference.
        self.exchange_fmol_h_mM = max(0., nam_input) / max(1e-12, bath_nam_mM - nam)

    @staticmethod
    def _nam_gate(nam, prpp, atp, nad):
        nam, prpp, atp, nad = (max(0., x) for x in (nam, prpp, atp, nad))
        # 0.05 mM NAD competition is an assumed effective scale.
        n = nam / (.000005 * (1. + nad / .05) + nam * (1. + nam / .003))
        return n * sat(prpp, .00063) * sat(atp, 7.4) / sat(2.5, 7.4)

    def _consumer_gate(self, gene, half, nad, nam):
        # Product inhibition of sirtuins by NAM is substrate dependent.
        inhibit = 1. / (1. + max(0., nam) / .05) if gene.startswith("SIRT") else 1.
        return self.ref[gene] * sat(nad, half) * inhibit

    def initial(self):
        return self._initial.copy()

    def flux(self, state, *, active_u, nad_mM, atp_mM, prpp_mM, ppi_mM, growth_h):
        nam_f, nmn_f, adpr_f = np.maximum(0., np.asarray(state, dtype=float))
        nam, nmn, adpr = nam_f / self.vol, nmn_f / self.vol, adpr_f / self.vol
        nad, atp, prpp, ppi = (max(0., x) for x in (nad_mM, atp_mM, prpp_mM, ppi_mM))
        nampt = (self.nampt_fraction * self.nampt_cap * max(0., active_u["NAMPT"]) / self.ref["NAMPT"]
                 * self._nam_gate(nam, prpp, atp, nad))
        nmnat = (self.nmnat_fraction * self.nmnat_cap * max(0., active_u["NMNAT1"]) / self.ref["NMNAT1"]
                 * sat(nmn, .016) * sat(atp, .043) / (1. + ppi / .1))
        # The reference PPi for the forward normalization is 2 µM.
        # Match the constructor's capacity calibration at that value.
        consumers = []
        for gene, half, weight, ref in zip(self._consumer, self._nad_half, self._weights, self.consumer_ref, strict=True):
            gate = self._consumer_gate(gene, half, nad, nam)
            consumers.append(self.ref_use * weight * gate / ref
                             * max(0., active_u[gene]) / self.ref[gene])
        use = sum(consumers)
        hydrolysis = (self.nudt_fraction * self.nudt_cap * max(0., active_u["NUDT5"]) / self.ref["NUDT5"]
                      * sat(adpr, .040))
        exchange = self.exchange_fmol_h_mM * (self.bath_nam_mM - nam)
        derivative = np.array((use - nampt + exchange - growth_h * nam_f,
                               nampt - nmnat - growth_h * nmn_f,
                               use - hydrolysis - growth_h * adpr_f))
        # The caller's NAD-total correction already has -growth*adjustment.
        # Subtract dilution of the fixed reference amount here exactly once.
        nad_change = nmnat - use - growth_h * self.ref_nad
        ppi_out = nampt + nmnat
        return NicotinamideFlux(derivative, nad_change, nampt, hydrolysis, ppi_out, nampt,
                                nampt, nmnat, hydrolysis, sum(consumers[1:]), {
            "nicotinamide_nampt_fmol_h": nampt, "nicotinamide_nmnat_fmol_h": nmnat,
            "nicotinamide_nad_use_fmol_h": use, "nicotinamide_adpr_hydrolysis_fmol_h": hydrolysis,
            "nicotinamide_bath_exchange_fmol_h": exchange,
            "nicotinamide_reference_use_fraction": self.ref_use / (self.ref_nad / 8.),
        })
