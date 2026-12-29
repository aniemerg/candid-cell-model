"""P37198. PMID 24574455 finds 1:1:1 stoichiometry in solution with
NUP54 contacting both NUP62 and NUP58. PMID 11244088 concerns the
atypical PKC-binding p62 scaffold and does not establish an equivalent
role for nucleoporin NUP62. Model the pore route only.

Free NUP54 can be tied up in the NUP62 pair if NUP58 is scarce.
The completed trimer supplies l08_nup62 and its XPOT transit step.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l08_nup62 import trimers
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ChannelTrimer(Component):
    source = (
        "Assume NUP62 joins first for this assembly cohort. Stable "
        "contacts and 1 T recruitment at 32 U partner, matching central "
        "channel assembly. No inferred obligatory subunit order."
    )
    central: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    binding = parameter(1 / (32 * U * T), nonnegative=True)
    recruit = cycle(rate=binding * central * first,
                    per_cycle=[move(1, central, pair), spend(1, first)], publish_extent=True)
    finish = cycle(rate=binding * pair * second,
                   per_cycle=[move(1, pair, trimer), spend(1, second)], publish_extent=True)


central, first, second, pair = (
    cell.stock(cytosol, name, U) for name in
    ("free_nup54", "free_nup62", "free_nup58", "nup54_nup62")
)
route = ChannelTrimer(central=central, first=first, second=second, pair=pair, trimer=trimers)
parts: tuple[Component, ...] = (route,)
# Supply free partners instead of the equivalent preformed trimers.
start: dict[Stock, Quantity] = {s: 0 * U for s in (central, first, second, pair)}
