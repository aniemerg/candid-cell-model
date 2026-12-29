"""C1 hydroxylation on the matrix face of the inner membrane.

Q9Y2Z9 GO:0004497 IEA 773072, GO:0110142 IPI 773112. Human UniProt
Q9Y2Z9 and PMID 38425362 place a second COQ6 step downstream of COQ4.
Follow only that step, starting after C5 processing. Buffer protons,
flavin and product water.

RH-81259. The curated human catalytic activity names two reduced
[2Fe-2S]-[ferredoxin] per monooxygenation, not NADPH. This step pooled
FDXR and FDX2 transfer into a direct NADPH debit, so ubiquinone
synthesis drew on the pyridine nucleotide and never competed for the
carrier. It now spends two reduced FDX2 of l06_fdxr and returns two
oxidized, as the reaction states, so COQ6 competes with reductive
cluster fusion for aconitase, with the reverse route of
l03_fdxr_return, and with the FDX1 clients for reducing equivalents,
and NADPH reaches it only through FDXR.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions.l06_fdxr import oxidized as spent_carrier, reduced as carrier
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
    # Two carriers per monooxygenation (RHEA:81259). Keep the earlier
    # 1/T at unit inputs by reading the pair as one donor term, so the
    # rate is unchanged at 1 U reduced carrier.
    activity = parameter(1 / (U * U * U * T), nonnegative=True)
    ceiling = parameter(1 / T, nonnegative=True)
    access = share(oxidant, capacity=ceiling * oxidant, grant=proportional)
    hydroxylate = cycle(
        rate=activity * active * substrate * oxidant * donor,
        per_cycle=[spend(1, substrate), spend(1, oxidant), spend(2, donor),
                   form(1, product), form(2, spent)],
        publish_extent=True,
    )


active = cell.stock(matrix, "active_coq6", U)
enzyme = CoqHydroxylation(active=active, substrate=phenol, product=dihydroxy,
                          oxidant=oxygen, donor=carrier, spent=spent_carrier)
parts: tuple[Component, ...] = (
    enzyme,
    synthesis(active, 0.1 * U / T, source="Assume steady imported active supply."),
    degradation(active, 0.1 / T, source="Assume mean lifetime 10 T."),
)
# Reduced FDX2 keeps its policy in l03_fdxr_return and matrix oxygen its
# own share above. Illustrative: vary FDXR or matrix NADPH and compare
# dihydroxy product with aconitase maturation.
start: dict[Stock, Quantity] = {active: 1 * U}
