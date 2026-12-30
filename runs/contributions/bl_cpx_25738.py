'Human Complex Portal CPX-25738, complex-9606.tsv line 1749. CERF chromatin remodelling complex, SMARCA5 variant. SMARCA5 O60264 x1, CECR2 Q9BXF3 x1. ECO:0005546(biological system reconstruction evidence based on paralogy evidence used in manual assertion). Entry references, PMIDs 15640247, 28801535.'

# Provisional SMARCA5 and CECR2 form of CERF. Use the common nuclear SNF2H pool. Evidence for
# this combination is by paralogy.
# Occupied SNF2H is no longer free for BAZ1A, BAZ2A or nuclear myosin. Assembly does not assign
# ATP use or a chromatin substrate.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# The assembly consumes one unit of each input and returns both input units on release.
# Free-chain loss excludes the assembled cohort.
# Assume shared encounter capacity for the two inputs. At a combined free amount of 0.5 U the
# association request is half its dilute value. This gives no measured equilibrium constant.
# Assume dissociation on a 10 T mean time scale before competing draws.
# Free CECR2 starts at 0.5 U. Its assumed 0.05/T loss gives a free mean lifetime of 20 T.
# Supply combines synthesis, maturation and delivery at 0.05 U/T.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l06_norc import snf2h as left
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Assembly(Component):
    source = 'Human Complex Portal CPX-25738, complex-9606.tsv line 1749. CERF chromatin remodelling complex, SMARCA5 variant. SMARCA5 O60264 x1, CECR2 Q9BXF3 x1. ECO:0005546(biological system reconstruction evidence based on paralogy evidence used in manual assertion). Entry references, PMIDs 15640247, 28801535. Assumed limited kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    on_rate = parameter(0.5 / (U * T), nonnegative=True)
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


right = cell.stock(nucleus, "free_cecr2", U)
pair = cell.stock(nucleus, "cpx_25738_smarca5_cecr2", U)
route = Assembly(
    left=left, right=right, pair=pair,
).named("cpx_25738_assembly")
parts: tuple[Component, ...] = (
    route,
    Access(pool=right).named("cpx_25738_free_chain_access"),
    synthesis(right, 0.05 * U / T,
              source="Assumed free-chain input including maturation and localization in U/T."),
    degradation(right, 0.05 / T,
                source="Assumed first-order free-chain loss in 1/T. Bound copies leave this pool."),
)
start: dict[Stock, Quantity] = {
    right: 0.5 * U,
    pair: 0 * U,
}
