"""At fixed IMPDH1 input compare GMPS and pyrophosphate use after
a cytosolic XTP pulse. One purine retains the ribose and one phosphate
on XMP. The other two phosphates remain together in PPi.
"""
from cellmodel import Component, Quantity, Stock, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l10_itpa import active, reaction, itp, ditp, ppi
from runs.contributions.l12_impdh1 import xmp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class XtpRecovery(Component):
    source = (
        "MAR08488 RHEA:28611. PMID 11278832 recombinant human ITPA "
        "XTP Km 0.57 +/- 0.21 mM at 0.1 mM/U. Assume l10_itpa 1/T "
        "turnover without converting 640/s. Reserve ITP and dITP "
        "occupancies first, then use remaining sites for XTP. "
        "Buffer Mg, water and H+."
    )
    enzyme: Stock = reads_amount(U)
    ribo: Stock = reads_amount(U)
    deoxy: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    midpoint = parameter(5.7 * U, within=(0.001, 1000))
    _capacity = reaction.turnover * enzyme / (1 + ribo / (5.1*U) + deoxy / (3.1*U))
    hydrolyze = cycle(rate=_capacity * substrate / (midpoint + substrate),
                      per_cycle=[move(1, substrate, product), form(1, released)], publish_extent=True)


xtp = cell.stock(cytosol, "xtp", U)
parts: tuple[Component, ...] = (
    XtpRecovery(enzyme=active, ribo=itp, deoxy=ditp, substrate=xtp, product=xmp, released=ppi),
)
start: dict[Stock, Quantity] = {xtp: 0 * U}
