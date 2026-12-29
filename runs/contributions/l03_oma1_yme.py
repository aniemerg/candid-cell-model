"""R-HSA-9840564, PMIDs 25433032 and 26923599. Follow the
ATP-depletion branch only in the presence of already activated
OMA1. Represent OMA1-dependent inactivation and subsequent turnover
as one net retirement. No claim of six direct OMA1 cuts. Existing
IMS-facing YME1L1 uses the matrix index, OMA1 the cytosolic index.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_oma1 import active as oma
from runs.contributions.l03_yme1l1 import active as yme, atp_c
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class YmeRetirement(Component):
    source = (
        "Permit only client-free hexamers. Assume ATP protection "
        "complementary to IMSProcessing ATP response, with rapid IMS "
        "equilibration. ATP binding protects without hydrolysis here. "
        "Borrow one T OPA1 cleavage scale for loss of a hexamer "
        "at unit active OMA1 and absent ATP. Water buffered."
    )
    protease: Stock = reads_amount(U)
    target: Stock = reads_amount(U)
    nucleotide: Stock = reads_amount(U)
    remnants: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    retire = cycle(
        rate=activity * protease * target * (1 * U) / (1 * U + nucleotide),
        per_cycle=[spend(1, target), form(6, remnants)], publish_extent=True,
    )


remnants = cell.stock(matrix, "oma1_retired_yme1l1_chain_equivalents", U)
parts: tuple[Component, ...] = (
    YmeRetirement(protease=oma, target=yme, nucleotide=atp_c, remnants=remnants),
)
# At fixed active OMA1 compare COX4I1 capture after low versus high
# ATP exposure. Count six chains per free and client-bound hexamer
# plus remnants, adjusting for basal hexamer delivery and turnover.
start: dict[Stock, Quantity] = {remnants: 0 * U}
