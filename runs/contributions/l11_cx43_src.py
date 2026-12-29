"""At fixed potassium offset and matched apposed Cx43, compare
junctional transfer and DAB2 capture while varying RIL-mediated SRC
inactivation. Count six local plus six opposing connexins per closed
channel. Each carries one additional phosphate on the local side.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l09_annular import plaque
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l12_met_pxn import enzyme
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SrcClosure(Component):
    source = (
        "R-HSA-191656 PMID 12907686 and PMID 11124251 cellular "
        "c-Src studies support reduced coupling following Cx43 "
        "tyrosine phosphorylation. Assume junctional access for "
        "the existing competent adhesion SRC cohort. Use a single "
        "effective Tyr265 transfer per pair followed by immediate "
        "closure. Assume no reopening or internalization of the "
        "modified fraction during this pulse. Borrow paxillin unit "
        "site activity and buffer H+. Reuse DAB2 plaque allocation."
    )
    src: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    close = cycle(rate=transfer * src * available * atp,
                  per_cycle=[move(1, available, closed), move(1, atp, adp)], publish_extent=True)


closed = cell.stock(cytosol, "paired_cx43_py265_closed", U)
parts: tuple[Component, ...] = (
    SrcClosure(src=enzyme, available=plaque, closed=closed, atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {closed: 0 * U}
