"""Compare loop closure at equal CP message with and without PAIP2B.
Count stripped CP in template totals, but count its displaced PABPC1
in the inhibitor complex. Neither the cap nor poly(A) is removed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l06_cp_loop import message
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TailDisplacement(Component):
    source = (
        "UniProt Q9ULR5, PMID 16804161 supports PABPC1 displacement and "
        "repression on polyadenylated messages. Assume one functional PABPC1 "
        "on the open CP template and reversible transfer to one PAIP2B, "
        "distinct from tethered PAIP2 inhibition in l05_paip2. Assume "
        "equal bimolecular exchange rates at unit pools (1/T), no access "
        "during scanning, no decay over the pulse."
    )
    coated: Stock = reads_amount(U)
    inhibitor: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    sequestered: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    restore = parameter(1 / (U * T), nonnegative=True)
    displace = cycle(rate=capture * coated * inhibitor, publish_extent=True,
                     per_cycle=[move(1, coated, exposed), move(1, inhibitor, sequestered)])
    reload = cycle(rate=restore * exposed * sequestered,
                   per_cycle=[move(1, exposed, coated), move(1, sequestered, inhibitor)])


free = cell.stock(cytosol, "free_paip2b", U)
bound = cell.stock(cytosol, "paip2b_pabpc1", U)
stripped = cell.stock(cytosol, "cp_eif4e_exposed_poly_a", U)
transfer = TailDisplacement(coated=message, inhibitor=free, exposed=stripped, sequestered=bound)
parts: tuple[Component, ...] = (transfer,)
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U, stripped: 0 * U}
