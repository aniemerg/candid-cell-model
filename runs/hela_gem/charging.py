"""Cytosolic aminoacylation capacity at the current amino acid and ATP amounts."""

import numpy as np

from .network import CHARGING
from .units import AA, E, L, Q


class Charging:
    """The 20 signed ligations share the translation job and its ATP bill.

    Apparent substrate saturation is a ceiling, not another multiplicative
    penalty on protein synthesis. Assume rapid tRNA turnover on an hourly
    time scale. The host's QTRT and ribosome effects stay upstream.
    """

    def __init__(self, enzymes, policy):
        # Each cytosolic charging column also has a PPA1 turnover.
        # Remove that distinct common constraint from the site selector.
        self.usage = enzymes.usage[:, CHARGING].copy()
        self.usage[enzymes.i["PPA1"]] = 0.0
        if not np.array_equal(self.usage.sum(axis=0), np.ones(len(AA))):
            raise ValueError("Expected one synthetase for each cytosolic amino acid")
        self.sites = np.flatnonzero(self.usage.sum(axis=1))
        self.usage = self.usage[self.sites]
        # Transfer an order-of-magnitude estimate to the unresolved
        # specificities. Assumed 10 uM amino acid and 100 uM ATP.
        self.km = np.full(len(AA), 0.010)
        self.atp = np.full(len(AA), 0.100)
        # Chen et al., doi:10.1093/nar/gkq763 Table 2. Cognate substrate
        # aminoacylation, not ATP-PPi exchange. Mixed uses recombinant
        # human cytosolic enzyme expressed in bacteria. The slower
        # comparison uses the reported insect-expression values together.
        if policy.lars_assay == "slow":
            self.km[L], self.atp[L] = 0.0075, 0.773
        else:
            self.km[L], self.atp[L] = 0.00297, 0.1121

    def limit(self, caps, free, d):
        concentrations = free / d.whole_pl
        concentrations[[Q, E]] = free[[Q, E]] / d.amino_pl
        atp = d.cyt_atp / d.whole_pl
        saturation = concentrations / (self.km + concentrations) * atp / (self.atp + atp)
        cyt = d.request.cyt_aa
        # Budget occupied time for the entire actual amino acid mixture.
        # The two EPRS1 activities conservatively share a single time
        # budget. They are domains of the same translated protein.
        work = self.usage @ cyt
        time = self.usage @ (cyt / np.maximum(saturation, 1.0e-15))
        access = np.divide(work, time, out=np.ones_like(time), where=time > 0)
        access[(self.usage @ ((saturation == 0) & (cyt > 0))) > 0] = 0.0
        caps[self.sites] *= access
