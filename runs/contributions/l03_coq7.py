"""Q99807 RHEA:81211, Q9NZJ6 and PMID 38425362.

Track a distinct pre-existing demethoxy-Q10 pulse at the matrix face.
l10_coq4 owns all new ring input and preassembled COQ5/7/3 capacity.
Here reserve a late unit only while processing an extra ring entering
after COQ5, reducing its availability for upstream rings. One effective
unit includes a competent COQ7:COQ9 and COQ3, with no claim about
metabolon stoichiometry. Return oxidized Q10 to respiratory competition.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l03_mettl8 import sam, sah
from runs.contributions.l03_oxidation import nad, nadh
from runs.contributions.l03_tmlhe import oxygen
from runs.contributions.l10_coq4 import late
from runs.contributions.l10_respiration import ubiquinone
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class DemethoxyCompletion(Component):
    source = (
        "PMID 23445365: 68.1 micromolar Km in pH 7 Tris and 204 in "
        "deuterated buffer for 2-methoxy-5-methyl-1,4-benzoquinone. "
        "Neither value describes membrane DMQ10. Split the model 2 T "
        "residence equally between oxidation and methylation at unit "
        "pools. Assume protected occupancy and free exits up to 2/T. "
        "Buffer water, protons and the diiron center."
    )
    free: Stock = reads_amount(U)
    dmq: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    sam: Stock = reads_amount(U)
    sah: Stock = reads_amount(U)
    q: Stock = reads_amount(U)
    hydroxylation = parameter(1 / (U * U * U * T), nonnegative=True)
    methylation = parameter(1 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(free, capacity=ceiling * free, grant=proportional)
    hydroxylate = cycle(
        rate=hydroxylation * free * dmq * donor * oxygen,
        per_cycle=[spend(1, free), spend(1, dmq), spend(1, donor), spend(1, oxygen),
                   form(1, bound), form(1, spent)], publish_extent=True,
    )
    methylate = cycle(
        rate=methylation * bound * sam,
        per_cycle=[spend(1, bound), spend(1, sam), form(1, free), form(1, q), form(1, sah)],
        publish_extent=True,
    )


dmq = cell.stock(matrix, "demethoxy_q10", U)
bound = cell.stock(matrix, "late_coq_with_3_demethyl_q10", U)
route = DemethoxyCompletion(free=late, dmq=dmq, bound=bound, donor=nadh, spent=nad,
                            oxygen=oxygen, sam=sam, sah=sah, q=ubiquinone)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {dmq: 0 * U, bound: 0 * U}
