"""P11171. PMID 1647028 uses EGFR in vitro. For erythroid 4.1R
select intact-cell PKC evidence instead (PMID 21542582, Ser312
and Ser331 in their numbering). Compare glycophorin C attachment
and adducin access as cortical PKC varies. Include marked once in
EPB41 totals with two phosphate equivalents.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_fscn1 import kinase, atp_c, adp_c
from runs.contributions.l01_sptb import band41
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ErythroidMark(Component):
    source = (
        "Choose active PKC alpha for the available PKC cohort. Assume "
        "access after dissociation and negligible rebinding of doubly "
        "marked 4.1R during pulse. Combine two transfers into a 1 T "
        "unit-input step as for shootin. Omit slow reversal."
    )
    kinase: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * U * T), nonnegative=True)
    mark = cycle(rate=activity * kinase * plain * donor * donor,
                 per_cycle=[move(1, plain, marked), move(2, donor, spent)], publish_extent=True)


marked = cell.stock(cytosol, "erythroid_epb41_ps312_ps331", U)
parts: tuple[Component, ...] = (
    ErythroidMark(kinase=kinase, plain=band41, marked=marked, donor=atp_c, spent=adp_c),
)
start: dict[Stock, Quantity] = {marked: 0 * U}
