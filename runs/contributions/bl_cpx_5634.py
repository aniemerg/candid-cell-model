'Human Complex Portal CPX-5634, complex-9606.tsv line 548. Eukaryotic translation initiation factor 4F, EIF4A2 and EIF4G1 variant. EIF4E P06730 x1, EIF4G1 Q04637 x1, EIF4A2 Q14240 x1. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 19239892, 29169064.'

# EIF4A2 can bind the EIF4G1 scaffold on an eIF4E-capped MAP1B message. Assume the generic
# scaffold in l05_cap is eIF4G1 for this cohort. The interaction and message assignment are
# provisional. Only the free helicase remains available to other templates.
# An occupied scaffold cannot support simultaneous basal loading. Dissociation restores the
# licensed template. Any successful loading uses l04_eif4f stoichiometry and the existing MAP1B
# ribosome and product pathway.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# Count one scaffold, one helicase and one eIF4E-capped template in the complex. Neither
# free-chain turnover nor scaffold-only initiation sees these copies.
# Borrow the 1/(U² T) loading coefficient from l04_eif4f. A successful event takes one free
# ribosome, transfers one ATP to ADP and phosphate, and returns capped mRNA, scaffold and
# active helicase. Only the existing translation component completes the protein.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l05_cap as template, translation
from runs.contributions.l04_eif4f import H10Loading
from runs.contributions.l05_cap import licensed as left
from runs.contributions.l05_cap import scaffold as scaffold
from runs.contributions.l06_eif4a2 import active as right
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Assembly(Component):
    source = 'Human Complex Portal CPX-5634, complex-9606.tsv line 548. Eukaryotic translation initiation factor 4F, EIF4A2 and EIF4G1 variant. EIF4E P06730 x1, EIF4G1 Q04637 x1, EIF4A2 Q14240 x1. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 19239892, 29169064. Assumed limited kinetics in U and T.'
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


pair = cell.stock(cytosol, "cpx_5634_eif4e_eif4g1_eif4a2", U)
route = Assembly(
    left=left, right=right, pair=pair,
).named("cpx_5634_assembly")
parts: tuple[Component, ...] = (
    route,
    Access(pool=pair).named("cpx_5634_cap_access"),
    H10Loading(complete=pair, capped=template.cap, scaffold=scaffold, enzyme=right,
               free=translation.free, engaged=template.engaged, atp=atp_c, adp=adp_c,
               pi=phosphate_c).named("cpx_5634_map1b_loading"),
)
start: dict[Stock, Quantity] = {
    pair: 0 * U,
}
