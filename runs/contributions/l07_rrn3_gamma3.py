"""Replace a fraction of gamma1 trimer with the optional gamma3 cohort.

OPM-Q9UGI9-Q9NYV6. PMID 19815529 supports AMPK phosphorylation of
TIF-IA S635. Select the existing alpha2-beta1-gamma3 comparison
trimer. Catalysis is by alpha2. Gamma3 sets the nucleotide response.
Nuclear access and beta1 pairing are assumptions, not evidence of
selective RRN3 targeting or native muscle trimer composition.

At equal initial alpha2 activity compare the AMP dependence of Pol I
waiting in marked pairs versus SL1 loading. Include nucleotide protection
of the active trimer from l10_alpha2. Free and bound S635P are the same
products as for gamma1 and unavailable for repeated phosphorylation.
"""
from cellmodel import Component, Quantity, Stock
from runs.contributions.l07_gamma3_pgc1 import GammaThreeTransfer, active, atp_c, adp_c
from runs.contributions.l07_rrn3_ampk import r, marked, paired


class GammaThreeRrn3(GammaThreeTransfer):
    source = "PMID 26542978. Use 0.4/(U² T) as for gamma1 without direct AMP gain at high ATP."


parts: tuple[Component, ...] = tuple(
    GammaThreeRrn3(kinase=active, client=x, marked=y, atp=atp_c,
                   adp=adp_c).named(f"rrn3_gamma3_{label}")
    for label, x, y in (("free", r.free, marked), ("pair", r.pair, paired))
)
start: dict[Stock, Quantity] = {}
