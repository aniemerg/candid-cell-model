'Human Complex Portal CPX-18979, complex-9606.tsv line 1669. CAPRIN1-G3BP2, stress granules assembly regulating complex. CAPRIN1 Q14444 x1, G3BP2 Q9UN86 x1. ECO:0005546(biological system reconstruction evidence based on paralogy evidence used in manual assertion). Entry references, PMIDs 36279435, 38492217, 34901782, 27022092, 17210633.'

# G3BP2 recruits CAPRIN1 or USP10 exclusively, following the shared pocket described in
# CPX-26723. Both G3BP paralogs use the same free CAPRIN1.
# A G3BP2 pair occupies CAPRIN1 otherwise available to G3BP1. A 40S encounter counts one
# waiting unit, without inferring the number of complete granules.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# Only competition is modeled. The free pair has no assigned 40S residence.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.bl_cpx_26723 import right as right
from runs.contributions.l05_granule import caprin as left
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Assembly(Component):
    source = 'Human Complex Portal CPX-18979, complex-9606.tsv line 1669. CAPRIN1-G3BP2, stress granules assembly regulating complex. CAPRIN1 Q14444 x1, G3BP2 Q9UN86 x1. ECO:0005546(biological system reconstruction evidence based on paralogy evidence used in manual assertion). Entry references, PMIDs 36279435, 38492217, 34901782, 27022092, 17210633. Assumed limited kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    on_rate = parameter(0.5 / (U * T), nonnegative=True)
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


pair = cell.stock(cytosol, "cpx_18979_caprin1_g3bp2", U)
route = Assembly(
    left=left, right=right, pair=pair,
).named("cpx_18979_assembly")
parts: tuple[Component, ...] = (
    route,
)
start: dict[Stock, Quantity] = {
    pair: 0 * U,
}
