"""PMID 22006950 supports PATJ recruitment of p114RhoGEF via
its terminal motif at epithelial boundaries and activation by Lulu2.
Resolve a mobile cohort before the existing junctional GEF pool.
Select CRB3A:PALS1:PATJ in one apical patch. Assume local handoff
before ZO-3 bridging, without assigning overlapping PDZ sites.
Cingulin retention after release remains implicit.

Vary mobile ARHGEF18 with local input withheld and Lulu2 present.
Compare ZO-3 bridging and RhoA GDP replacement. Count one apical
trimer and one GEF in the arrival state. Delivery does not exchange
nucleotide until the subsequent Lulu2 step.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_epb41l4b import free
from runs.contributions.l02_patj import PatjBridge
from runs.contributions.l06_crb3 import ternary
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ApicalGefArrival(Component):
    source = "Match the 2 T PATJ escape scale to give equal chances of local retention and return."
    docked: Stock = reads_amount(U)
    patch: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    delivery = parameter(0.5 / T, nonnegative=True)
    arrive = cycle(rate=delivery * docked, per_cycle=[move(1, docked, local), form(1, patch)],
                   publish_extent=True)


mobile = cell.stock(cytosol, "mobile_arhgef18", U)
docked = cell.stock(cytosol, "crb3a_pals1_patj_arhgef18", U)
parts: tuple[Component, ...] = (
    PatjBridge(receptor=mobile, matrix=ternary, bound=docked).named("patj_p114_dock"),
    ApicalGefArrival(docked=docked, patch=ternary, local=free),
    Access(pool=docked).named("patj_p114_access"),
    Access(pool=mobile).named("mobile_p114_access"),
    synthesis(mobile, 0 * U/T, source="Optional mobile p114 input."),
    degradation(mobile, 0.05/T, source="Borrow free junctional ARHGEF18 lifetime."),
)
start: dict[Stock, Quantity] = {mobile: 0 * U, docked: 0 * U}
