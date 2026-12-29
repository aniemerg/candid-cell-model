"""C1 hydroxylation on the matrix face of the inner membrane.

Q9Y2Z9 GO:0004497 IEA 773072, GO:0110142 IPI 773112. Human UniProt
Q9Y2Z9 and PMID 38425362 place a second COQ6 step downstream of COQ4.
Follow only that step, starting after C5 processing. Pool FDXR and FDX2
transfer as fast delivery of one electron pair from matrix NADPH per
monooxygenation. Buffer protons, flavin and product water.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions.l03_p5cs import nadph, nadp
from runs.contributions.l03_tmlhe import oxygen
from runs.contributions.l10_coq4 import phenol, dihydroxy
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CoqHydroxylation(Component):
    source = (
        "Assume 1 U/T at unit inputs, linear low-availability dependence. "
        "Share one matrix oxygen pool per T with other oxygenases."
    )
    active: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    oxidant: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * U * T), nonnegative=True)
    ceiling = parameter(1 / T, nonnegative=True)
    access = share(oxidant, capacity=ceiling * oxidant, grant=proportional)
    reducing_access = share(donor, capacity=ceiling * donor, grant=proportional)
    hydroxylate = cycle(
        rate=activity * active * substrate * oxidant * donor,
        per_cycle=[spend(1, substrate), spend(1, oxidant), spend(1, donor),
                   form(1, product), form(1, spent)],
        publish_extent=True,
    )


active = cell.stock(matrix, "active_coq6", U)
enzyme = CoqHydroxylation(active=active, substrate=phenol, product=dihydroxy,
                          oxidant=oxygen, donor=nadph, spent=nadp)
parts: tuple[Component, ...] = (
    enzyme,
    synthesis(active, 0.1 * U / T, source="Assume steady imported active supply."),
    degradation(active, 0.1 / T, source="Assume mean lifetime 10 T."),
)
# Use the P5CS matrix NADPH cohort, distinct from cytosolic NADPH.
start: dict[Stock, Quantity] = {active: 1 * U}
