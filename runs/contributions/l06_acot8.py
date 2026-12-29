"""At fixed straight-chain acyl-CoA, vary active ACOX1 and follow free CoA.
For a closed input pulse, remaining ester plus oxidation and hydrolysis
extents recovers input. Only the oxidative branch produces peroxide.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l05_catalase import acyl, peroxisome
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AcylHydrolysis(Component):
    source = (
        "Q15067 row 430917 and PMID 29287774 support straight-chain "
        "oxidation by ACOX1. Human ACOT8 (O14734, PMIDs 9153233 and "
        "9299485) hydrolyses straight-chain esters. Restrict this pulse "
        "to common substrate such as palmitoyl-CoA, excluding branched "
        "and very long chains. Buffered water. Match l05_catalase unit "
        "pool oxidation at 1 U enzyme, allow both unit requests per T."
    )
    enzyme: Stock = reads_amount(U)
    ester: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    coa: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(ester, capacity=limit * ester, grant=proportional)
    transfer = parameter(1 / (U * T), nonnegative=True)
    hydrolyze = cycle(rate=transfer * enzyme * ester,
                      per_cycle=[move(1, ester, acid), form(1, coa)], publish_extent=True)


active = cell.stock(peroxisome, "active_acot8", U)
acid = cell.stock(peroxisome, "free_straight_chain_fatty_acid", U)
coa = cell.stock(peroxisome, "coa", U)
split = AcylHydrolysis(enzyme=active, ester=acyl, acid=acid, coa=coa)
supply = synthesis(active, 0 * U / T, source="Optional peroxisomal ACOT8 pulse.")
loss = degradation(active, 0.05 / T, source="Illustrative 20 T active lifetime.")
parts: tuple[Component, ...] = (split, supply, loss)
start: dict[Stock, Quantity] = {active: 0 * U, acid: 0 * U, coa: 0 * U}
