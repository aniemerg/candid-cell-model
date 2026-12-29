"""PMIDs 8548803 and 19001501. Human mitotic Eg5 association
and Xenopus binding assays support increased capture after CDK1
tail phosphorylation with unchanged velocity. Interpret existing
l01_kif11 states as the high-binding cohort. Replace preactivated
input with naive tetramers for this comparison.

Vary active cyclin B1-CDK1 at fixed motor and track input. Sum
paired advances in both cohorts. Each motor holds four subunits
and zero, one or two lattice dimers. Assume one sentinel phosphate
per activated tetramer, lost with free motor retirement.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_kif11 import SpindleSlide, free, polymer, atp_c, adp_c, phosphate_c
from runs.contributions.l06_ireb2 import pair
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class TailMark(Component):
    source = (
        "Borrow mitotic 1/(U² T) transfer scale. Resolve marking "
        "only while free. Assume fourfold weaker unmarked capture "
        "on either track with equal off rates. No reset in this pulse."
    )
    kinase: Stock = reads_amount(U)
    naive: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    mark = cycle(rate=transfer * kinase * naive * atp,
                 per_cycle=[move(1, naive, ready), move(1, atp, adp)], publish_extent=True)


naive, single, bridge = states = tuple(cell.stock(cytosol, "unmarked_eg5_" + name, U)
                                     for name in ("tetramer", "single", "bridge"))
parts: tuple[Component, ...] = (
    Access(pool=naive).named("naive_eg5_access"),
    Access(pool=single).named("naive_eg5_single_access"),
    degradation(naive, 0.05 / T, source="Match free marked Eg5 loss."),
    TailMark(kinase=pair, naive=naive, ready=free, atp=atp_c, adp=adp_c),
    SpindleSlide(motor=naive, track=polymer, single=single, bridge=bridge, atp=atp_c,
                 adp=adp_c, pi=phosphate_c, bind=0.25 / (U * T)).named("naive_eg5_slide"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
