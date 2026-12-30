'Human Complex Portal CPX-889, complex-9606.tsv line 278. NONO-PSPC1 RNA-binding complex. NONO Q15233 x1, PSPC1 Q8WXF1 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 22416126, 35886974.'

# Nuclear NONO and PSPC1 form a protein pair. RNA occupancy and assembly of intact paraspeckles
# remain unresolved.
# Each subunit also binds SFPQ. Occupancy here can change the balance of the two SFPQ dimers
# and indirectly change SFPQ available for PTK6.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# The assembly consumes one unit of each input and returns both input units on release.
# Free-chain loss excludes the assembled cohort.
# Assume shared encounter capacity for the two inputs. At a combined free amount of 0.6 U the
# association request is half its dilute value. This gives no measured equilibrium constant.
# Assume dissociation on a 12.5 T mean time scale before competing draws.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.bl_cpx_7764 import right as right
from runs.contributions.bl_cpx_7765 import right as left
from runs.nuclear_inventory import cell, nucleus


class Assembly(Component):
    source = 'Human Complex Portal CPX-889, complex-9606.tsv line 278. NONO-PSPC1 RNA-binding complex. NONO Q15233 x1, PSPC1 Q8WXF1 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 22416126, 35886974. Assumed limited kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    on_rate = parameter(0.4 / (U * T), nonnegative=True)
    off_rate = parameter(0.08 / T, nonnegative=True)
    scale = parameter(0.6 * U, within=(0.05, 5))
    associate = cycle(
        rate=on_rate * left * right / (1 + (left + right) / scale),
        per_cycle=[spend(1, left), spend(1, right), form(1, pair)], publish_extent=True,
    )
    dissociate = cycle(
        rate=off_rate * pair,
        per_cycle=[spend(1, pair), form(1, left), form(1, right)], publish_extent=True,
    )


pair = cell.stock(nucleus, "cpx_889_nono_pspc1", U)
route = Assembly(
    left=left, right=right, pair=pair,
).named("cpx_889_assembly")
parts: tuple[Component, ...] = (
    route,
)
start: dict[Stock, Quantity] = {
    pair: 0 * U,
}
