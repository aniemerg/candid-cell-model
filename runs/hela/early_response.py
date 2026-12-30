"""A conditional FOS/JUN response at the cyclin D1 locus.

EGR1 is present in the frozen HeLa transcript table but has no matched
protein or turnover row in the frozen abundance set. Do not assign it an
invented protein stock. This alternative follows the induced FOS chain
from induction.py into the CCND1 response described by l07_fos_sumo.

https://www.nature.com/articles/1210133 reports serum-dependent complexes
containing beta-catenin, TCF4, c-Fos, c-Jun, JunB and JunD on a cyclin D1
TCF site. AP-1 potentiated transcription through the TCF site in the
reported promoter assays. https://pubmed.ncbi.nlm.nih.gov/10567390/ also
supports an AP-1-dependent CCND1 response in JEG-3 cells. Neither study
provides a HeLa affinity, nuclear fraction or response weight. We use one
representative FOS:JUN pair and a TCF7L2:beta-catenin-dependent site.
The other AP-1 combinations and chromatin states are unresolved.

Amounts are U, using the same live competent chains as the shared cell.
The assumed nuclear fractions, effective dissociation amounts, three
competent locus equivalents per cell, and relative output weights are
replaceable. Three is a scenario for aneuploid HeLa, not a measured locus
copy number. Binding equilibrates rapidly on the transcription timescale.
No new proteins, RNA or synthesis costs are introduced. The sole output
is a multiplier on the cell's existing CCND1 transcription request.
"""

from dataclasses import dataclass
from math import sqrt


# Exact accession and gene pairs in frozen/abundance/copies.csv.gz and
# frozen/transcripts/stocks.csv.gz. FOS is already owned by induction.py.
GENES = (("JUN", "P05412"), ("CCND1", "P24385"),
         ("CTNNB1", "P35222"), ("TCF7L2", "Q9NQB0"))


@dataclass(frozen=True)
class EarlyResponseFlux:
    transcription: dict[str, float]
    readouts: dict[str, float]


def _pair(a, b, kd):
    """Equilibrium AB for finite pools, in U, with stable quadratic root."""
    a, b = max(0., a), max(0., b)
    total = a + b + kd
    return 2. * a * b / (total + sqrt(max(0., total * total - 4. * a * b)))


def _ap1_site(fos, jun, sites, dimer_kd, site_kd):
    """Free dimer plus bound dimer conserve both FOS and JUN.

    Sites already contain TCF7L2:beta-catenin. Solve the monotone
    mass-action equation for free FOS:JUN by bisection. Each bound site
    withholds one FOS and one JUN from the free dimer equilibrium.
    """
    fos, jun, sites = max(0., fos), max(0., jun), max(0., sites)
    lo, hi = 0., min(fos, jun)
    for _ in range(40):
        dimer = (lo + hi) * .5
        bound = sites * dimer / (site_kd + dimer)
        f, j = fos - dimer - bound, jun - dimer - bound
        if f < 0. or j < 0. or f * j < dimer_kd * dimer:
            hi = dimer
        else:
            lo = dimer
    dimer = (lo + hi) * .5
    return dimer, sites * dimer / (site_kd + dimer)


class EarlyResponse:
    """Rapid finite binding for the supported conditional CCND1 route."""

    def __init__(self, reference_u, copies_per_u):
        if copies_per_u <= 0.:
            raise ValueError("Positive copies per U required")
        # Nuclear access is a replaceable fraction of competent live chains.
        # CTNNB1 has a substantial adhesion-associated pool outside this
        # route. These fractions are assumptions, not HeLa measurements.
        self.nuclear_fos = .5
        self.nuclear_jun = .5
        self.nuclear_beta = .1
        self.nuclear_tcf = .5
        self.sites_u = 3. / copies_per_u
        f0 = self.nuclear_fos * max(0., reference_u["FOS"])
        j0 = self.nuclear_jun * max(0., reference_u["JUN"])
        b0 = self.nuclear_beta * max(0., reference_u["CTNNB1"])
        t0 = self.nuclear_tcf * max(0., reference_u["TCF7L2"])
        if min(f0, j0, b0, t0) <= 0.:
            raise ValueError("Positive reference response chains required")
        # Effective dissociation amounts, U. No measured HeLa Kd is
        # available. A quarter of the smaller pool allows substantial
        # exchange while keeping both partners limiting under depletion.
        self.dimer_kd = .25 * min(f0, j0)
        self.tcf_kd = .25 * min(b0, t0)
        tc0 = _pair(b0, t0, self.tcf_kd)
        self.tcf_site_kd = tc0
        self.ap1_site_kd = .25 * min(f0, j0)
        self._beta0, self._ap10 = self._occupancy(f0, j0, b0, t0)[1:]
        if min(self._beta0, self._ap10) <= 0.:
            raise ValueError("Positive reference response occupancy required")

    def _occupancy(self, fos, jun, beta, tcf):
        # TCF:beta assembles from finite nuclear pools. Its promoter-bound
        # share is removed before sites become eligible for FOS:JUN.
        tc = _pair(beta, tcf, self.tcf_kd)
        beta_site = _pair(tc, self.sites_u, self.tcf_site_kd)
        dimer, ap1_site = _ap1_site(fos, jun, beta_site,
                                   self.dimer_kd, self.ap1_site_kd)
        return dimer, beta_site, ap1_site

    def flux(self, *, active_u):
        """Return a CCND1 multiplier using delivered competent chains."""
        f = self.nuclear_fos * max(0., float(active_u["FOS"]))
        j = self.nuclear_jun * max(0., float(active_u["JUN"]))
        b = self.nuclear_beta * max(0., float(active_u["CTNNB1"]))
        t = self.nuclear_tcf * max(0., float(active_u["TCF7L2"]))
        dimer, beta_site, ap1_site = self._occupancy(f, j, b, t)
        # Basal, TCF-dependent, and AP-1-potentiated output shares are
        # assumed. They sum to one at the reference state. AP-1 contributes
        # only on the TCF-dependent site, matching the cited assay.
        factor = .40 + .25 * beta_site / self._beta0 + .35 * ap1_site / self._ap10
        return EarlyResponseFlux({"CCND1": factor}, {
            "early_response_free_fos_jun_u": dimer,
            "early_response_tcf_site_u": beta_site,
            "early_response_ap1_site_u": ap1_site,
            "early_response_ccnd1_factor": factor,
        })
