"""Optional epithelial ARID1A occupancy of the shared CDH1 promoter.

Reactome R-HSA-9766293 and PMID 24293408, 36420658 support the positive
promoter context. Exon-associated repression (doi:10.1038/s41388-021-01930-2)
precludes extrapolating this sign across cell states. Use free promoter-
competent nuclear ARID1A, excluding the neuronal and muscle complements.
Other cofactors are implicit. No specific motor recruitment is inferred.

Compare supply of 0 and 0.05 U/T at matched ZEB2 and productive Pol II.
Assume mutually exclusive effective footprints. Vacant + ZEB2-bound +
ARID1A-bound stays at 0.001 U. Only vacant sites retain the original
basal output. The occupied branch writes to the same RNA, reserving
at most 0.002 U of the background Pol II weight.
"""

from cellmodel import Component, Quantity, Stock, T, U, external, flow, reads_amount
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import l04_zeb2 as cdh, transcription as tx
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class CadherinRecruitment(PromoterBinding):
    source = "R-HSA-9766293. Borrow association and release scales from the ZEB2 footprint."


class OccupiedCadherin(Component):
    source = (
        "PMID 36420658. Assume twice the basal weight per occupied promoter "
        "for an illustrative increase. No measured fold change transferred."
    )
    bound: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    productive: Stock = reads_amount(U)
    actb: Stock = reads_amount(U)
    aldh2: Stock = reads_amount(U)
    rna: Stock = reads_amount(U)
    produce = flow(
        source=external("implicit_nucleotides"), target=rna,
        rate=2 * ac.elongation.turnover * productive * ac.recruitable.of(bound, opened, closed)
        / (actb + aldh2 + 1 * U), publish_total=True,
    )


factor = cell.stock(nucleus, "epithelial_arid1a", U)
bound = cell.stock(nucleus, "cdh1_arid1a", U)
start: dict[Stock, Quantity] = {factor: 0 * U, bound: 0 * U}
supply = pt.synthesis(factor, 0 * U / T, source="Optional epithelial promoter context.")
occupancy = CadherinRecruitment(
    free=factor, vacant=cdh.vacant, bound=bound, opened=ac.opened, closed=ac.closed,
)
output = OccupiedCadherin(
    bound=bound, opened=ac.opened, closed=ac.closed, productive=ac.productive,
    actb=tx.actb_available, aldh2=tx.aldh2_available, rna=cdh.rna,
)
parts: tuple[Component, ...] = (
    occupancy, output, supply,
    pt.degradation(factor, 0.05 / T, source="Borrow GBAF's 20 T mean lifetime when free."),
    RemodelerAccess(pool=factor).named("epithelial_arid1a_access"),
    RemodelerAccess(pool=cdh.vacant).named("cdh1_footprint_access"),
)
