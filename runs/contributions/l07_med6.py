"""MED6-limited restoration of a promoter-competent Mediator pool.

O75586 GO:0016592, GO:0051123 and GO:0060261. Conserved head structures
(doi:10.1038/nature11670, fission yeast) and human PIC–Mediator
(doi:10.1038/s41586-021-03555-7) motivate one structural MED6 per core.
Model an effective final assembly step without asserting a biochemical
order or independent MED6 catalysis. Newly competent cores must still
compete between CDK8 and PIC docking. Only the latter supports Pol II
loading and contributes to the ACTB and ALDH2 precursor processing load.

Existing cores already contain MED6. For a matched reconstruction move
0.5 U from med.core to precursor, then supply 0 or 0.5 U free MED6.
Count core + docked + kinase-bound plus either precursor or free MED6
for the two balances. Assume stable assembly over a 4 T interval and
a closed pulse of partners. No second supply or direct RNA source.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l07_mediator as med
from runs.nuclear_inventory import cell, nucleus


class HeadCompletion(Component):
    source = "O75586. Borrow 2/(U T) from PIC capture to resolve delivery within one interval."
    med6: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    association = parameter(2 / (U * T), nonnegative=True)
    finish = cycle(
        rate=association * med6 * precursor,
        per_cycle=[spend(1, med6), spend(1, precursor), form(1, complete)],
        publish_extent=True,
    )


med6 = cell.stock(nucleus, "available_med6", U)
precursor = cell.stock(nucleus, "mediator_lacking_med6", U)
start: dict[Stock, Quantity] = {med6: 0 * U, precursor: 0 * U}
completion = HeadCompletion(med6=med6, precursor=precursor, complete=med.core)
parts: tuple[Component, ...] = (completion,)
