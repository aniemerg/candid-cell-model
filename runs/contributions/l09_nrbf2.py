"""OmniPath Q8TB45-Q96F24. PMID 28059666 in mammalian cells:
mTORC1 phosphorylation switches NRBF2 binding preference away
from ATG14/Beclin. Model the enhancement of ULK association by
the unmarked cohort. Keep NRBF2-independent assembly intact.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_bp1_priming import deptor
from runs.contributions.l06_gator import active
from runs.contributions.l09_pi3p import er_beclin, surface, recruited, atp_c, adp_c, phosphate_c
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NRBF2Switch(Component):
    source = (
        "Use one effective phosphate per NRBF2 unit and assume "
        "2 T reactivation by excess phosphatases. Borrow l06_bp1_priming "
        "DEPTOR inhibition ceiling of 65% at saturation and 1 U midpoint "
        "from a different substrate. Assume one NRBF2 per patch, rapid "
        "exchange after recruitment and 1 T assembly at unit reactants "
        "as in l09_pi3p. Approximate a closed NRBF2 pulse."
    )
    kinase: Stock = reads_amount(U)
    inhibitor: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    patch: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    reversal = parameter(0.5 / T, nonnegative=True)
    association = parameter(1 / (U * T), nonnegative=True)
    _fraction = 1 - 0.65 * inhibitor / (1 * U + inhibitor)
    mark = cycle(rate=activity * kinase * free * atp * _fraction,
                 per_cycle=[move(1, free, marked), move(1, atp, adp)])
    reset = cycle(rate=reversal * marked, per_cycle=[move(1, marked, free), form(1, pi)])
    capture = cycle(rate=association * patch * free,
                    per_cycle=[move(1, patch, bound), spend(1, free)])
    escape = cycle(rate=reversal * bound, per_cycle=[move(1, bound, patch), form(1, free)])
    recruit = cycle(rate=association * bound * scaffold,
                    per_cycle=[move(1, bound, assembled), spend(1, scaffold), form(1, free)],
                    publish_extent=True)


free = cell.stock(cytosol, "available_nrbf2", U)
marked = cell.stock(cytosol, "phospho_nrbf2", U)
bound = cell.stock(cytosol, "nrbf2_primed_beclin_patch", U)
parts: tuple[Component, ...] = (
    NRBF2Switch(kinase=active, inhibitor=deptor, free=free, marked=marked, patch=er_beclin,
                scaffold=surface, bound=bound, assembled=recruited, atp=atp_c, adp=adp_c, pi=phosphate_c),
    Access(pool=free).named("nrbf2_access"),
    Access(pool=bound).named("bound_nrbf2_access"),
)
start: dict[Stock, Quantity] = {free: 0 * U, marked: 0 * U, bound: 0 * U}
