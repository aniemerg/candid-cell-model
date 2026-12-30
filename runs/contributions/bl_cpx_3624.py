'Human Complex Portal CPX-3624, complex-9606.tsv line 412. Alternative nuclear cap-binding complex. NCBP1 Q09161 x1, NCBP3 Q53F19 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 29703953, 24354960.'

# Alternative nuclear cap-binding pair. NCBP3 binds the cap. NCBP1 also enters the canonical
# cap-binding complex with NCBP2.
# Can recruitment of the optional NCBP3 partner change free NCBP1 available to canonical CBC
# assembly? Keep capped RNA loading and export outside this branch. Do not assume all NCBP3 is
# exclusive to this pair in cells.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# The assembly consumes one unit of each input and returns both input units on release.
# Free-chain loss excludes the assembled cohort.
# Assume shared encounter capacity for the two inputs. At a combined free amount of 0.8 U the
# association request is half its dilute value. This gives no measured equilibrium constant.
# Assume dissociation on a 4 T mean time scale before competing draws.
# Free NCBP3 starts at 0.5 U. Its assumed 0.05/T loss gives a free mean lifetime of 20 T.
# Supply combines synthesis, maturation and delivery at 0.1 U/T.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l04_cbc import cbp80 as left
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Assembly(Component):
    source = 'Human Complex Portal CPX-3624, complex-9606.tsv line 412. Alternative nuclear cap-binding complex. NCBP1 Q09161 x1, NCBP3 Q53F19 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 29703953, 24354960. Assumed limited kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    on_rate = parameter(0.6 / (U * T), nonnegative=True)
    off_rate = parameter(0.25 / T, nonnegative=True)
    scale = parameter(0.8 * U, within=(0.05, 5))
    associate = cycle(
        rate=on_rate * left * right / (1 + (left + right) / scale),
        per_cycle=[spend(1, left), spend(1, right), form(1, pair)], publish_extent=True,
    )
    dissociate = cycle(
        rate=off_rate * pair,
        per_cycle=[spend(1, pair), form(1, left), form(1, right)], publish_extent=True,
    )


right = cell.stock(nucleus, "free_ncbp3", U)
pair = cell.stock(nucleus, "cpx_3624_ncbp1_ncbp3", U)
route = Assembly(
    left=left, right=right, pair=pair,
).named("cpx_3624_assembly")
parts: tuple[Component, ...] = (
    route,
    Access(pool=right).named("cpx_3624_free_chain_access"),
    synthesis(right, 0.1 * U / T,
              source="Assumed free-chain input including maturation and localization in U/T."),
    degradation(right, 0.05 / T,
                source="Assumed first-order free-chain loss in 1/T. Bound copies leave this pool."),
)
start: dict[Stock, Quantity] = {
    right: 0.5 * U,
    pair: 0 * U,
}
