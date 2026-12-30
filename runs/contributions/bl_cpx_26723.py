'Human Complex Portal CPX-26723, complex-9606.tsv line 1987. G3BP2-USP10, deubiquitinase complex. USP10 Q14694 x1, G3BP2 Q9UN86 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 27022092, 38492217, 34901782, 36279435, 17210633.'

# Free G3BP2 recruits USP10 through a site shared with CAPRIN1. Use a separate uncommitted
# cohort alongside the premodified DVL3-associated G3BP2 in l06_dvl3.
# USP10 occupancy competes with the existing G3BP1 contact. The assembly does not establish a
# specific ribosomal deubiquitination reaction.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# Only competition is modeled. The free pair has no assigned 40S residence.
# Free G3BP2 starts at 0.2 U. Its assumed 0.04/T loss gives a free mean lifetime of 25 T.
# Supply combines synthesis, maturation and delivery at 0.02 U/T.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l05_granule import usp10 as left
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Assembly(Component):
    source = 'Human Complex Portal CPX-26723, complex-9606.tsv line 1987. G3BP2-USP10, deubiquitinase complex. USP10 Q14694 x1, G3BP2 Q9UN86 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 27022092, 38492217, 34901782, 36279435, 17210633. Assumed limited kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    on_rate = parameter(0.3 / (U * T), nonnegative=True)
    off_rate = parameter(0.05 / T, nonnegative=True)
    scale = parameter(0.5 * U, within=(0.05, 5))
    associate = cycle(
        rate=on_rate * left * right / (1 + (left + right) / scale),
        per_cycle=[spend(1, left), spend(1, right), form(1, pair)], publish_extent=True,
    )
    dissociate = cycle(
        rate=off_rate * pair,
        per_cycle=[spend(1, pair), form(1, left), form(1, right)], publish_extent=True,
    )


right = cell.stock(cytosol, "free_g3bp2", U)
pair = cell.stock(cytosol, "cpx_26723_usp10_g3bp2", U)
route = Assembly(
    left=left, right=right, pair=pair,
).named("cpx_26723_assembly")
parts: tuple[Component, ...] = (
    route,
    Access(pool=right).named("cpx_26723_free_chain_access"),
    synthesis(right, 0.02 * U / T,
              source="Assumed free-chain input including maturation and localization in U/T."),
    degradation(right, 0.04 / T,
                source="Assumed first-order free-chain loss in 1/T. Bound copies leave this pool."),
)
start: dict[Stock, Quantity] = {
    right: 0.2 * U,
    pair: 0 * U,
}
