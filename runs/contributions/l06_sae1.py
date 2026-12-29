"""Q9UBE0, R-HSA-2990833. For a subunit-limited comparison
replace an initial portion of free assembled E1 with matching
unassembled subunits. Vary SAE1 alone and compare SUMO1 versus
SUMO2 charging of UBC9. Count one SAE1 and one UBA2 per free
or SUMO-loaded E1. Keep existing assembled background supply
and loss with l10_uba2. No ATP debit until SUMO activation.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l10_uba2 import e1
from runs.nuclear_inventory import cell, nucleus


class E1Assembly(Component):
    source = (
        "PMIDs 10187858 and 15660128 support the SAE1:UBA2 "
        "heterodimer. Treat finite nuclear precursors as competent "
        "and assembly as stable over the charging pulse. Assume "
        "1/(U T) encounter to match unit-input UBC9 handoff. "
        "PMID 35579278 EV2 Tab3 row 9774 total 27000 SAE1 copies "
        "per hepatocyte cannot specify free nuclear fraction or U."
    )
    small: Stock = reads_amount(U)
    catalytic: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    pair = cycle(rate=capture * small * catalytic,
                 per_cycle=[move(1, small, enzyme), spend(1, catalytic)], publish_extent=True)


small = cell.stock(nucleus, "free_sae1", U)
large = cell.stock(nucleus, "free_uba2", U)
parts: tuple[Component, ...] = (E1Assembly(small=small, catalytic=large, enzyme=e1).named("sae1_e1assembly"),)
start: dict[Stock, Quantity] = {small: 0 * U, large: 0 * U}
