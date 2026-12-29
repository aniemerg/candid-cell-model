"""MAR04678. Select the CROT component in an optional local
butyryl-CoA pulse. Human Q9UKG9 favors C6–C10, so treat this C4
pair as a weaker model substrate. No direct exchange with matrix
or cytosol and no claim that CROT dominates C4 transfer.

At fixed C10 shortening compare octanoylcarnitine output and
ACAA1 access when starting C4 is CoA-bound versus carnitine-bound.
Count one C4 in either form, and include both in their respective
carrier totals. A pulse of ester can reverse the net transfer.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l10_crot import active, carnitine, coa, peroxisome
from runs.nuclear_inventory import cell


class ShortCrot(Component):
    source = (
        "Use the existing CROT supply and loss at dilute mixed load. "
        "Assume one quarter the C8 transfer coefficient in each "
        "direction for a weak-substrate comparison."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    ester: Stock = reads_amount(U)
    activity = parameter(0.25 / (U * U * T), nonnegative=True)
    forward = cycle(rate=activity * enzyme * donor * carrier,
                    per_cycle=[move(1, donor, free), move(1, carrier, ester)], publish_extent=True)
    reverse = cycle(rate=activity * enzyme * ester * free,
                    per_cycle=[move(1, free, donor), move(1, ester, carrier)], publish_extent=True)


butyryl = cell.stock(peroxisome, "butyryl_coa", U)
ester = cell.stock(peroxisome, "butyrylcarnitine", U)
parts: tuple[Component, ...] = (
    ShortCrot(enzyme=active, donor=butyryl, free=coa, carrier=carnitine, ester=ester),
)
start: dict[Stock, Quantity] = {butyryl: 0 * U, ester: 0 * U}
