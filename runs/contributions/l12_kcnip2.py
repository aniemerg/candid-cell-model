"""R-HSA-5577234, PMID 26016905. Select normal cardiac Kv4.3
and KChIP2. Borrow 4:4 stoichiometry from the KChIP1 structure
doi:10.1038/nn1822. Resolve separate homogeneous auxiliary cohorts
with no mixed tetramers or exchange after delivery.

At fixed KCND3 and zero KChIP1 compare positive and absent KChIP2
during a single opening pulse. Follow Na/K pump demand and total
intracellular plus extracellular K. Count four of each chain in every
assembled state, including the competing KChIP1 states for KCND3.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l08_kcnd3 import TransientOutward, pore, potassium_in, potassium_out
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CardiacOutward(TransientOutward):
    source = (
        "Match KChIP1 assembly 0.25/(U T), rapid delivery, imposed "
        "opening off by default, 2/T closure and 1/(U T) permeability "
        "to isolate partner supply. Ignore recovery over this pulse."
    )


auxiliary, resting, conducting, inactive = states = tuple(
    cell.stock(cytosol, name, U) for name in
    ("free_kcnip2", "resting_kv43_kcnip2", "open_kv43_kcnip2", "inactive_kv43_kcnip2")
)
window = CardiacOutward(pore=pore, auxiliary=auxiliary, resting=resting, conducting=conducting,
                        inactive=inactive, inside=potassium_in, outside=potassium_out)
parts: tuple[Component, ...] = (Access(pool=pore).named("kcnd3_access"), window)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
