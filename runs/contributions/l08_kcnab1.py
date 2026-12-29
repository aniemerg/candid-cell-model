"""Q14722. PMID 12130714 supports association of Kv beta1.2 with
human Kv1.5. PMID 9763623 supports open-pore obstruction by beta1.
Select this channel function only. The generic aldehyde reaction
does not specify a physiological substrate in the channel complex.

At fixed depolarization and closed Kv1.5 supply compare K efflux
with and without available beta1.2. Include blocked in the Kv1.5
tetramer balance and count one regulatory unit per blocked pore.
No ionic movement through obstructed pores, even with outward drive.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_kcna5 import opened
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class KvBetaBlock(Component):
    source = (
        "Count available local beta1.2 regulatory units in tetramer "
        "equivalents. Lump accessibility and pore engagement into a "
        "single encounter with 2/T block at unit supply, matching Kv1.4 "
        "inactivation. Assume 1 T blocked residence and protected "
        "surface complexes until release. No PKC pulse or cofactor "
        "cycling. Existing open-channel allocation includes block."
    )
    available: Stock = reads_amount(U)
    conducting: Stock = reads_amount(U)
    blocked: Stock = reads_amount(U)
    association = parameter(2 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    engage = cycle(rate=association * available * conducting,
                   per_cycle=[spend(1, available), move(1, conducting, blocked)], publish_extent=True)
    detach = cycle(rate=release * blocked,
                   per_cycle=[move(1, blocked, conducting), form(1, available)], publish_extent=True)


# Stable regulatory cohort over one activation pulse.
available = cell.stock(cytosol, "available_kvbeta12_units", U)
blocked = cell.stock(cytosol, "kv15_kvbeta12_blocked", U)
route = KvBetaBlock(available=available, conducting=opened, blocked=blocked)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {available: 0 * U, blocked: 0 * U}
