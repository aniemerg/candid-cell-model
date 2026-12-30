'Human Complex Portal CPX-6417, complex-9606.tsv line 839. bZIP transcription factor complex, ATF2-FOSL1. ATF2 P15336 x1, FOSL1 P15407 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 31799611, 28186491, 23661758.'

# Only the free nuclear bZIP heterodimer is counted. Interaction evidence supports pairing.
# Cellular abundance, affinity and occupancy are unknown.
# How does this pair affect the availability of ATF2 for phosphorylation and c-Fos pairing and
# FOSL1 for its JUN pair? Record only the pair and its release. Do not assign a promoter,
# action on DNA or a specific downstream target.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# The assembly consumes one unit of each input and returns both input units on release.
# Free-chain loss excludes the assembled cohort.
# Assume shared encounter capacity for the two inputs. At a combined free amount of 0.5 U the
# association request is half its dilute value. This gives no measured equilibrium constant.
# Assume dissociation on a 5 T mean time scale before competing draws.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l05_notch4_ap1 import fra as right
from runs.contributions.l07_atf2 import free as left
from runs.nuclear_inventory import cell, nucleus


class Assembly(Component):
    source = 'Human Complex Portal CPX-6417, complex-9606.tsv line 839. bZIP transcription factor complex, ATF2-FOSL1. ATF2 P15336 x1, FOSL1 P15407 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 31799611, 28186491, 23661758. Assumed limited kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    on_rate = parameter(0.5 / (U * T), nonnegative=True)
    off_rate = parameter(0.2 / T, nonnegative=True)
    scale = parameter(0.5 * U, within=(0.05, 5))
    associate = cycle(
        rate=on_rate * left * right / (1 + (left + right) / scale),
        per_cycle=[spend(1, left), spend(1, right), form(1, pair)], publish_extent=True,
    )
    dissociate = cycle(
        rate=off_rate * pair,
        per_cycle=[spend(1, pair), form(1, left), form(1, right)], publish_extent=True,
    )


pair = cell.stock(nucleus, "cpx_6417_atf2_fosl1", U)
route = Assembly(
    left=left, right=right, pair=pair,
).named("cpx_6417_assembly")
parts: tuple[Component, ...] = (
    route,
)
start: dict[Stock, Quantity] = {
    pair: 0 * U,
}
