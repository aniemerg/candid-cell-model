"""Two transfers per newly primed free BP2. Cap-bound BP2 can only
enter after dissociation. Compare eIF4G3-dependent MAP1B starts at
matched BP2 with different Rag inputs. Include singly marked BP2.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l05_4ebp1 import mtor, atp_c, adp_c
from runs.contributions.l06_bp1_priming import deptor
from runs.contributions.l06_bp2 import plain, modified
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FreeBP2Priming(Component):
    source = (
        "Q13542 PMID 25533957 dual Thr37/46 phosphorylation weakens "
        "4E-BP2 binding to eIF4E. Assume accessible free substrate and "
        "a short-lived single-mark intermediate committed to the second "
        "transfer. Borrow BP1 priming 1/(U^2 T), DEPTOR dependence "
        "from l06_bp1_priming (eLife 68799). No site order assigned."
    )
    substrate: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    inhibitor: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    suppression = parameter(0.65, within=(0, 1))
    _hazard = activity * kinase * atp * (1 - suppression * inhibitor / (1 * U + inhibitor))
    first = cycle(rate=_hazard * substrate, per_cycle=[move(1, substrate, intermediate), move(1, atp, adp)])
    second = cycle(rate=_hazard * intermediate, per_cycle=[move(1, intermediate, product), move(1, atp, adp)],
                   publish_extent=True)


single = cell.stock(cytosol, "monophospho_eif4ebp2", U)
parts: tuple[Component, ...] = (
    Access(pool=plain).named("free_bp2_access"),
    FreeBP2Priming(substrate=plain, intermediate=single, product=modified,
                   kinase=mtor, inhibitor=deptor, atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {single: 0 * U}
