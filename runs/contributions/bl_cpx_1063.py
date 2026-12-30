'Human Complex Portal CPX-1063, complex-9606.tsv line 338. Importin complex, KPNA5 variant. KPNA5 O15131 x1, KPNB1 Q14974 x1. ECO:0005546(biological system reconstruction evidence based on paralogy evidence used in manual assertion). Entry references, PMIDs 20818336, 26173234.'

# Human import adapter KPNA5 associates with importin beta KPNB1. The modeled stock is an empty
# receptor pair on the cytosolic side. Cargo binding order is an assumption.
# How might a vacant KPNA5 pair affect KPNA1 cargo capture and the free beta receptor available
# to other adapters? Model only the mobile unmodified KPNB1 cohort used by l08_kpna1. No new
# pore passage, nuclear delivery or adapter recycling.
# Only vacant receptor assembly is represented here. Cargo identity, loading onto this pair and
# transport are outside this branch.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# The assembly consumes one unit of each input and returns both input units on release.
# Free-chain loss excludes the assembled cohort.
# Assume shared encounter capacity for the two inputs. At a combined free amount of 1.2 U the
# association request is half its dilute value. This gives no measured equilibrium constant.
# Assume dissociation on a 6.67 T mean time scale before competing draws.
# Free KPNA5 starts at 0.5 U. Its assumed 0.05/T loss gives a free mean lifetime of 20 T.
# Supply combines synthesis, maturation and delivery at 0.1 U/T.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l06_parp16 import target as left
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Assembly(Component):
    source = 'Human Complex Portal CPX-1063, complex-9606.tsv line 338. Importin complex, KPNA5 variant. KPNA5 O15131 x1, KPNB1 Q14974 x1. ECO:0005546(biological system reconstruction evidence based on paralogy evidence used in manual assertion). Entry references, PMIDs 20818336, 26173234. Assumed limited kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    on_rate = parameter(0.5 / (U * T), nonnegative=True)
    off_rate = parameter(0.15 / T, nonnegative=True)
    scale = parameter(1.2 * U, within=(0.05, 5))
    associate = cycle(
        rate=on_rate * left * right / (1 + (left + right) / scale),
        per_cycle=[spend(1, left), spend(1, right), form(1, pair)], publish_extent=True,
    )
    dissociate = cycle(
        rate=off_rate * pair,
        per_cycle=[spend(1, pair), form(1, left), form(1, right)], publish_extent=True,
    )


right = cell.stock(cytosol, "free_kpna5", U)
pair = cell.stock(cytosol, "cpx_1063_kpnb1_kpna5", U)
route = Assembly(
    left=left, right=right, pair=pair,
).named("cpx_1063_assembly")
parts: tuple[Component, ...] = (
    route,
    Access(pool=right).named("cpx_1063_free_chain_access"),
    synthesis(right, 0.1 * U / T,
              source="Assumed free-chain input including maturation and localization in U/T."),
    degradation(right, 0.05 / T,
                source="Assumed first-order free-chain loss in 1/T. Bound copies leave this pool."),
)
start: dict[Stock, Quantity] = {
    right: 0.5 * U,
    pair: 0 * U,
}
