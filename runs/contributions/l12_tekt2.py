"""Q9UIF3 GO:0160111, GO:0005879. Leung et al., Cell 2023,
Structural specializations of the sperm tail, comparison of doublet
architectures: borrow the conserved TEKT2/TEKT4 pairing motif only.
Bundle composition varies. Do not assume whole-bundle stoichiometry
or mutually exclusive binding with outer stabilizing factors.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l12_saxo1 import exposed, protected
from runs.nuclear_inventory import cell


class InnerSheath(Component):
    source = (
        "In a growing motile axoneme assume intact doublet amount scales "
        "incorporation opportunities for a dilute pool of partners. Both "
        "exposed and SAXO1-protected tracks count. Assume one pair per "
        "incorporation, 1 T loading at unit input and slow 10 T exchange. "
        "Bound counts retained material including any in detached fragments."
    )
    accessible: Stock = reads_amount(U)
    shielded: Stock = reads_amount(U)
    two: Stock = reads_amount(U)
    four: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    loading = parameter(1 / (U * U * T), nonnegative=True)
    exchange = parameter(0.1 / T, nonnegative=True)
    insert = cycle(rate=loading * (accessible + shielded) * two * four,
                   per_cycle=[spend(1, two), spend(1, four), form(1, retained)])
    release = cycle(rate=exchange * retained,
                    per_cycle=[spend(1, retained), form(1, two), form(1, four)])


tekt2 = cell.stock(cilium, "free_tekt2", U)
tekt4 = cell.stock(cilium, "free_tekt4", U)
paired = cell.stock(cilium, "sheath_tekt2_tekt4", U)
sheath = InnerSheath(accessible=exposed, shielded=protected, two=tekt2, four=tekt4, retained=paired)
parts: tuple[Component, ...] = (sheath,)
# Supply each partner in the motile scenario. Each free + paired is conserved.
start: dict[Stock, Quantity] = {tekt2: 0 * U, tekt4: 0 * U, paired: 0 * U}
