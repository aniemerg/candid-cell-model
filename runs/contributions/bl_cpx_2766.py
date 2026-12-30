'Human Complex Portal CPX-2766, complex-9606.tsv line 2385. CRL4-DCAF15 E3 ubiquitin ligase complex, CUL4A variant. RBX1 P62877 x1, CUL4A Q13619 x1, DDB1 Q16531 x1, DCAF15 Q66K64 x1, DDA1 Q9BW61 x1. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 31693891.'

# Assume the inferred nuclear DDB1, DDA1 and DCAF15 module can engage a CUL4A and RBX1 pair.
# Both cullins compete for that same intact module. Only attachment to a scaffold commits all
# five proteins.
# DDA1 is also available for the DET1 and COP1 route. DDB1 and both cullins support CRBN
# recruitment. The assumed order preserves all five chain identities, including scaffold
# activation. Only protein assembly is resolved. No client binding or modification is assumed.
# The reversible steps group whole chain equivalents. Each reverse event restores the two
# immediate inputs. The order and lifetimes of intermediates are illustrative. Rates use
# arbitrary amounts U and times T.
# Assume dilute encounters with rate proportional to both free inputs.
# Assume equal initial availability, supply and first-order free-chain loss for DCAF15. Bound
# copies are protected from free-chain turnover.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_crbn import cul4a as arm
from runs.contributions.l09_crbn import ddb1 as ddb1
from runs.contributions.l09_dda1 import dda1 as dda1
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell
from runs.nuclear_inventory import nucleus
from runs.protein_turnover import degradation, synthesis


class Contact(Component):
    source = 'Human Complex Portal CPX-2766, complex-9606.tsv line 2385. CRL4-DCAF15 E3 ubiquitin ligase complex, CUL4A variant. RBX1 P62877 x1, CUL4A Q13619 x1, DDB1 Q16531 x1, DCAF15 Q66K64 x1, DDA1 Q9BW61 x1. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 31693891. Reversible bookkeeping contacts, assumed rates in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    on_rate = parameter(0.2 / (U * T), nonnegative=True)
    off_rate = parameter(0.1 / T, nonnegative=True)
    bind = cycle(
        rate=on_rate * left * right,
        per_cycle=[spend(1, left), spend(1, right), form(1, joined)], publish_extent=True,
    )
    split = cycle(
        rate=off_rate * joined,
        per_cycle=[spend(1, joined), form(1, left), form(1, right)], publish_extent=True,
    )


dcaf15 = cell.stock(nucleus, "free_dcaf15", U)
binary = cell.stock(nucleus, "cpx_2766_binary", U)
receptor = cell.stock(nucleus, "cpx_2766_receptor", U)
complete = cell.stock(nucleus, "cpx_2766_complete", U)
parts: tuple[Component, ...] = (
    Access(pool=dcaf15).named("cpx_2766_dcaf15_access"),
    synthesis(dcaf15, 0.025 * U / T,
              source="Assumed mature free-chain supply in U/T including localization."),
    degradation(dcaf15, 0.05 / T,
                source="Assumed loss in 1/T on the unbound chain."),
    Access(pool=binary).named("cpx_2766_binary_access"),
    Contact(left=ddb1, right=dda1, joined=binary).named("cpx_2766_binary_contact"),
    Access(pool=receptor).named("cpx_2766_receptor_access"),
    Contact(left=binary, right=dcaf15, joined=receptor).named("cpx_2766_receptor_contact"),
    Contact(left=receptor, right=arm, joined=complete,
            on_rate=0.2 / (U * T)).named("cpx_2766_complete_contact"),
)
start: dict[Stock, Quantity] = {
    dcaf15: 0.5 * U,
    binary: 0 * U,
    receptor: 0 * U,
    complete: 0 * U,
}
