'Human Complex Portal CPX-26755, complex-9606.tsv line 2004. NUFIP1-ZNHIT3, C/D snoRNP assembly complex. ZNHIT3 Q15649 x1, NUFIP1 Q9UHK0 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 27594683, 41366789.'

# Protein-only NUFIP1 and ZNHIT3 pair before SNU13 and NOP58 recruitment. PMID 27594683
# supports the contact. The downstream four-protein assembly remains separate.
# Does occupancy in the binary state divert NUFIP1 from SNU13 capture and ZNHIT3 from the
# already formed module? Assume the pair dissociates before reuse.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# The assembly consumes one unit of each input and returns both input units on release.
# Free-chain loss excludes the assembled cohort.
# Assume shared encounter capacity for the two inputs. At a combined free amount of 1 U the
# association request is half its dilute value. This gives no measured equilibrium constant.
# Assume dissociation on a 5 T mean time scale before competing draws.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l04_znhit3 import free as right
from runs.contributions.l06_nufip1 import carrier as left
from runs.nuclear_inventory import cell, nucleus


class Assembly(Component):
    source = 'Human Complex Portal CPX-26755, complex-9606.tsv line 2004. NUFIP1-ZNHIT3, C/D snoRNP assembly complex. ZNHIT3 Q15649 x1, NUFIP1 Q9UHK0 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 27594683, 41366789. Assumed limited kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    on_rate = parameter(0.8 / (U * T), nonnegative=True)
    off_rate = parameter(0.2 / T, nonnegative=True)
    scale = parameter(1 * U, within=(0.05, 5))
    associate = cycle(
        rate=on_rate * left * right / (1 + (left + right) / scale),
        per_cycle=[spend(1, left), spend(1, right), form(1, pair)], publish_extent=True,
    )
    dissociate = cycle(
        rate=off_rate * pair,
        per_cycle=[spend(1, pair), form(1, left), form(1, right)], publish_extent=True,
    )


pair = cell.stock(nucleus, "cpx_26755_nufip1_znhit3", U)
route = Assembly(
    left=left, right=right, pair=pair,
).named("cpx_26755_assembly")
parts: tuple[Component, ...] = (
    route,
)
start: dict[Stock, Quantity] = {
    pair: 0 * U,
}
