'Human Complex Portal CPX-6415, complex-9606.tsv line 837. bZIP transcription factor complex, ATF2-DDIT3. ATF2 P15336 x1, DDIT3 P35638 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 20102225, 31799611, 28186491, 23661758.'

# Only the free nuclear bZIP heterodimer is counted. Interaction evidence supports pairing.
# Cellular abundance, affinity and occupancy are unknown.
# How does this pair affect the availability of ATF2 for phosphorylation and c-Fos pairing and
# DDIT3 for ATF4 pairing? Record only the pair and its release. Do not assign a promoter,
# action on DNA or a specific downstream target.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# The assembly consumes one unit of each input and returns both input units on release.
# Free-chain loss excludes the assembled cohort.
# Assume dilute association between the free inputs with negligible crowding over the interval.
# Assume dissociation on a 20 T mean time scale before competing draws.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.bl_cpx_6543 import right as right
from runs.contributions.l07_atf2 import free as left
from runs.nuclear_inventory import cell, nucleus


class Assembly(Component):
    source = 'Human Complex Portal CPX-6415, complex-9606.tsv line 837. bZIP transcription factor complex, ATF2-DDIT3. ATF2 P15336 x1, DDIT3 P35638 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 20102225, 31799611, 28186491, 23661758. Assumed collision kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    on_rate = parameter(0.2 / (U * T), nonnegative=True)
    off_rate = parameter(0.05 / T, nonnegative=True)
    associate = cycle(
        rate=on_rate * left * right,
        per_cycle=[spend(1, left), spend(1, right), form(1, pair)], publish_extent=True,
    )
    dissociate = cycle(
        rate=off_rate * pair,
        per_cycle=[spend(1, pair), form(1, left), form(1, right)], publish_extent=True,
    )


pair = cell.stock(nucleus, "cpx_6415_atf2_ddit3", U)
route = Assembly(
    left=left, right=right, pair=pair,
).named("cpx_6415_assembly")
parts: tuple[Component, ...] = (
    route,
)
start: dict[Stock, Quantity] = {
    pair: 0 * U,
}
