"""P61254 and PMID 18697920. Follow uL24/RPL26 in the human
large-subunit pathway alongside RPL35A. The exact capture order
and placement at the processed RNA boundary are illustrative.
Keep established mature ER ribosomes outside this assembly pulse.

Use the same free cytosolic RPL26 as TP53 translation. For a
resolved cohort enable 1/T nuclear arrival and set direct RPL35A
capture to zero. At equal TP53 message and processed RNA vary new
RPL26 templates. Compare message occupancy and RPL35A incorporation.
One RNA and uL24 remain in each waiting unit. Count handoff extent
as incorporation into RPL35A sets through GTPBP4 and maturation.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, move, parameter, proportional, reads_amount,
    share, spend,
)
from runs.contributions import l05_rpl35a as downstream, translation as tr
from runs.contributions.l06_rpl26 import factor
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class Ul24Assembly(Component):
    source = "Borrow RPL35A nuclear delivery and 1/(U T) capture. Default to the original TP53 pulse."
    protein: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    rna: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    transit = parameter(0 / T, nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    enter = flow(source=protein, target=nuclear, rate=transit * protein)
    bind = cycle(rate=capture * nuclear * rna,
                 per_cycle=[move(1, rna, waiting), spend(1, nuclear)])
    handoff = cycle(rate=capture * waiting * partner,
                    per_cycle=[move(1, waiting, loaded), spend(1, partner)], publish_extent=True)


message = cell.stock(cytosol, "rpl26_mrna", U)
engaged = cell.stock(cytosol, "rpl26_ribosomes", U)
nuclear = cell.stock(nucleus, "free_rpl26", U)
waiting = cell.stock(nucleus, "rpl26_processed_rrna", U)
class SharedDraw(Component):
    source = (
        "Default added so competing draws on one pool have a published split: "
        "proportional grants under two pool turnovers per T. Illustrative "
        "and replaceable. It binds only when combined demand exceeds it."
    )
    pool: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=ceiling * pool, grant=proportional)


parts: tuple[Component, ...] = (
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=factor).named("translate_rpl26"),
    Ul24Assembly(protein=factor, nuclear=nuclear, rna=downstream.rix.processed, waiting=waiting,
                 partner=downstream.imported, loaded=downstream.bound),
    Access(pool=factor).named("rpl26_access"),
    Access(pool=downstream.imported).named("nuclear_rpl35a_access"),
    degradation(nuclear, 0.1 / T, source="Borrow RPL35A orphan lifetime only after import."),
    SharedDraw(pool=nuclear).named("nucleus_free_rpl26_shared_draw"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (message, engaged, nuclear, waiting)}
