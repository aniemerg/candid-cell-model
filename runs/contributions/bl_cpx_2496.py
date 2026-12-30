'Human Complex Portal CPX-2496, complex-9606.tsv line 2254. bZIP transcription factor complex, BACH1-DDIT3. BACH1 O14867 x1, DDIT3 P35638 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 23661758, 28186491, 33809182.'

# Only the free nuclear bZIP heterodimer is counted. Interaction evidence supports pairing.
# Cellular abundance, affinity and occupancy are unknown.
# How does this pair affect the availability of BACH1 for MAFK or MAFG capture and DDIT3 for
# ATF4 pairing? Record only the pair and its release. Do not assign a promoter, action on DNA
# or a specific downstream target.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# The assembly consumes one unit of each input and returns both input units on release.
# Free-chain loss excludes the assembled cohort.
# Assume dilute association between the free inputs with negligible crowding over the interval.
# Assume dissociation on a 20 T mean time scale before competing draws.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.bl_cpx_6543 import right as right
from runs.contributions.l06b_bach1_are import bach1 as left
from runs.nuclear_inventory import cell, nucleus


class Assembly(Component):
    source = 'Human Complex Portal CPX-2496, complex-9606.tsv line 2254. bZIP transcription factor complex, BACH1-DDIT3. BACH1 O14867 x1, DDIT3 P35638 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 23661758, 28186491, 33809182. Assumed collision kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    on_rate = parameter(0.05 / (U * T), nonnegative=True)
    off_rate = parameter(0.05 / T, nonnegative=True)
    associate = cycle(
        rate=on_rate * left * right,
        per_cycle=[spend(1, left), spend(1, right), form(1, pair)], publish_extent=True,
    )
    dissociate = cycle(
        rate=off_rate * pair,
        per_cycle=[spend(1, pair), form(1, left), form(1, right)], publish_extent=True,
    )


pair = cell.stock(nucleus, "cpx_2496_bach1_ddit3", U)
route = Assembly(
    left=left, right=right, pair=pair,
).named("cpx_2496_assembly")
parts: tuple[Component, ...] = (
    route,
)
start: dict[Stock, Quantity] = {
    pair: 0 * U,
}
