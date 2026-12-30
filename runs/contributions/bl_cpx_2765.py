'Human Complex Portal CPX-2765, complex-9606.tsv line 2384. CRL4-DCAF15 E3 ubiquitin ligase complex, CUL4B variant. RBX1 P62877 x1, CUL4B Q13620 x1, DDB1 Q16531 x1, DCAF15 Q66K64 x1, DDA1 Q9BW61 x1. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 31693911, 30564455, 31693891.'

# Assume the inferred nuclear DDB1, DDA1 and DCAF15 module can engage a CUL4B and RBX1 pair.
# Both cullins compete for that same intact module. Only attachment to a scaffold commits all
# five proteins.
# DDA1 is also available for the DET1 and COP1 route. DDB1 and both cullins support CRBN
# recruitment. The assumed order preserves all five chain identities, including scaffold
# activation. Only protein assembly is resolved. No client binding or modification is assumed.
# The reversible steps group whole chain equivalents. Each reverse event restores the two
# immediate inputs. The order and lifetimes of intermediates are illustrative. Rates use
# arbitrary amounts U and times T.
# Assume dilute encounters with rate proportional to both free inputs.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.bl_cpx_2766 import receptor as receptor
from runs.contributions.l09_crbn import cul4b as arm
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell
from runs.nuclear_inventory import nucleus


class Contact(Component):
    source = 'Human Complex Portal CPX-2765, complex-9606.tsv line 2384. CRL4-DCAF15 E3 ubiquitin ligase complex, CUL4B variant. RBX1 P62877 x1, CUL4B Q13620 x1, DDB1 Q16531 x1, DCAF15 Q66K64 x1, DDA1 Q9BW61 x1. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 31693911, 30564455, 31693891. Reversible bookkeeping contacts, assumed rates in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    on_rate = parameter(0.3 / (U * T), nonnegative=True)
    off_rate = parameter(0.1 / T, nonnegative=True)
    bind = cycle(
        rate=on_rate * left * right,
        per_cycle=[spend(1, left), spend(1, right), form(1, joined)], publish_extent=True,
    )
    split = cycle(
        rate=off_rate * joined,
        per_cycle=[spend(1, joined), form(1, left), form(1, right)], publish_extent=True,
    )


complete = cell.stock(nucleus, "cpx_2765_complete", U)
parts: tuple[Component, ...] = (
    Contact(left=receptor, right=arm, joined=complete).named("cpx_2765_complete_contact"),
)
start: dict[Stock, Quantity] = {
    complete: 0 * U,
}
