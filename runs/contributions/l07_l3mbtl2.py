"""R-HSA-6804485. SUMO2 on L3MBTL2 in the RNF2-YAF2 PRC1.6 cohort.

PMID 24369422, human occupancy and H2Aub measurements. Assume one
L3MBTL2 per active PCGF6 set. Tag K675 and K700 successively in an
illustrative order. PIAS1 remains catalytic and each step releases
one UBC9. No chromatin recruitment bonus. Use a short interval before
tag removal or dissociation of modified assemblies.

Represent the local H2Aub bias in a responsive subset by higher net
writing at equal writer abundance. This does not establish direct
RNF2 stimulation or identify the contribution of PR-DUB. Compare
gain 1 and 1.5 at equal PIAS1 and SUMO2-loaded E2. Only the modified
fraction leaves the original buffered-ubiquitin writer. Count each
new state once for RNF2, YAF2 and PCGF6 and twice for SUMO in double.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_ring2 import active, Writer
from runs.contributions.l10_pias1 import ReceptorLicensing, pias1
from runs.contributions.l10_sumo2 import charged, free
from runs.nuclear_inventory import cell, nucleus, h2a, h2aub


class L3Transfer(ReceptorLicensing):
    source = "Assume PIAS1 transfer at 1/(U² T) per step as for ESR1, with SUMO2 on UBC9."


class L3Writer(Writer):
    source = "Assume 0.15/(U T) as for RNF2-YAF2, up to 50% higher in the doubly modified subset."


mono = cell.stock(nucleus, "prc16_yaf2_l3mbtl2_sumo2_k675", U)
double = cell.stock(nucleus, "prc16_yaf2_l3mbtl2_sumo2_k675_k700", U)
parts: tuple[Component, ...] = (
    RemodelerAccess(pool=active).named("prc16_yaf2_access"),
)
for name, before, after, rate in (("l3_k675", active, mono, 0.15), ("l3_k700", mono, double, 0.225)):
    parts += (
        L3Transfer(ligase=pias1, precursor=before, productive=after,
                   loaded=charged, spent=free).named(name + "_transfer"),
        L3Writer(enzyme=after, available=h2a, modified=h2aub,
                 activity=rate / (U * T)).named(name + "_write"),
    )
start: dict[Stock, Quantity] = {mono: 0 * U, double: 0 * U}
