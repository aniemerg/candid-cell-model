'Human Complex Portal CPX-8804, complex-9606.tsv line 1500. FOXP1-FOXP4 transcription factor complex. FOXP4 Q8IVH2 x1, FOXP1 Q9H334 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 25027557, 37485372.'

# A FOXP1 and FOXP4 pair requires one chain each from the same free nuclear fractions used for
# FOXP2 contacts.
# Occupying both alternative FOXP2 partners changes the availability of FOXP2 for promoter
# capture without assigning any direct promoter effect to this pair.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# The assembly consumes one unit of each input and returns both input units on release.
# Free-chain loss excludes the assembled cohort.
# Assume shared encounter capacity for the two inputs. At a combined free amount of 0.5 U the
# association request is half its dilute value. This gives no measured equilibrium constant.
# Assume dissociation on a 10 T mean time scale before competing draws.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.bl_cpx_8802 import right as left
from runs.contributions.bl_cpx_8805 import right as right
from runs.nuclear_inventory import cell, nucleus


class Assembly(Component):
    source = 'Human Complex Portal CPX-8804, complex-9606.tsv line 1500. FOXP1-FOXP4 transcription factor complex. FOXP4 Q8IVH2 x1, FOXP1 Q9H334 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 25027557, 37485372. Assumed limited kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    on_rate = parameter(0.2 / (U * T), nonnegative=True)
    off_rate = parameter(0.1 / T, nonnegative=True)
    scale = parameter(0.5 * U, within=(0.05, 5))
    associate = cycle(
        rate=on_rate * left * right / (1 + (left + right) / scale),
        per_cycle=[spend(1, left), spend(1, right), form(1, pair)], publish_extent=True,
    )
    dissociate = cycle(
        rate=off_rate * pair,
        per_cycle=[spend(1, pair), form(1, left), form(1, right)], publish_extent=True,
    )


pair = cell.stock(nucleus, "cpx_8804_foxp1_foxp4", U)
route = Assembly(
    left=left, right=right, pair=pair,
).named("cpx_8804_assembly")
parts: tuple[Component, ...] = (
    route,
)
start: dict[Stock, Quantity] = {
    pair: 0 * U,
}
