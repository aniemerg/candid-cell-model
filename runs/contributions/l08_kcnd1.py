"""Q9NSA2 RHEA:29463. Optional KChIP1-associated Kv4.1.
PMID 11423117 reports acceleration of Kv4.1 inactivation by KChIP1.
Assume a stable 4:4 population as in Kv4.3, with no bare or mixed
pores represented. This assumption concerns the tracked cohort only.

Apply equal opening rates to Kv4.1 and Kv4.3 during depolarization
and vary Kv4.1 chain availability at fixed KChIP1. Compare Kv4.3
assembly and Na/K pump turnover. Each assembled state retains four
KChIP1 and four pore chains with no renewal over the interval. Each
outward K movement adds one K to the pump-facing bath.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter
from runs.contributions.l08_kcnd3 import TransientOutward, auxiliary, potassium_in, potassium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Kv41(TransientOutward):
    source = (
        "Use Kv4.3 encounter, delivery, imposed opening and outward "
        "permeability. Assume an underlying 2/T inactivation scale "
        "and illustrate KChIP1 acceleration as twofold. No measured "
        "cross-isoform time ratio. Kv4.2 supplies shared KChIP1 access."
    )
    closure = parameter(4 / T, nonnegative=True)
    inactivate = flow(source=TransientOutward.conducting, target=TransientOutward.inactive,
                      rate=closure * TransientOutward.conducting)


pore, resting, conducting, inactive = (
    cell.stock(cytosol, name, U) for name in (
        "free_kcnd1", "resting_kv41", "open_kv41", "inactive_kv41",
    )
)
window = Kv41(pore=pore, auxiliary=auxiliary, resting=resting, conducting=conducting,
              inactive=inactive, inside=potassium_in, outside=potassium_out)
parts: tuple[Component, ...] = (window,)
start: dict[Stock, Quantity] = {s: 0 * U for s in (pore, resting, conducting, inactive)}
