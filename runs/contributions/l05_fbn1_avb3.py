"""R-HSA-2328037 PMID 8617364. Purified alphaVbeta3 bound
recombinant human fibrillin-1 fragments. Alpha5beta1 binding was
absent in that assay. Apply both routes only for intact microfibrils
with alpha5beta1 access as in PMID 12807887. Assume one overlapping
footprint per exposed FBN1 site, 1 T unit encounter and 2 T dwell
as for tenascin. Vary surface receptor supply at equal C-terminal
processing and compare tenascin contact and MMP2 capture. Include
one beta3 and talin per occupied site.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l12_fbn1 import FibrillinContact, sites
from runs.contributions.l02_tenascin import engaged
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BetaThreeFibrillin(FibrillinContact):
    source = __doc__


occupied = cell.stock(cytosol, "fibrillin1_alphav_beta3_talin", U)
parts: tuple[Component, ...] = (
    BetaThreeFibrillin(receptor=engaged, trimer=sites, bound=occupied),
)
start: dict[Stock, Quantity] = {occupied: 0 * U}
