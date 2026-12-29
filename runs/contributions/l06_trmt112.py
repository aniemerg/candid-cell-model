"""At fixed free TRMT112 vary unassembled THUMPD3 relative to N6AMT1.
Compare ETF1 methylation with tRNA-Gly delivery. For a closed assembly
comparison set both existing heterodimer supplies to zero and include
each assembled product in the TRMT112 total until complex retirement.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l05_n6amt1 import active as factor_mt
from runs.contributions.l06_thumpd3 import active as trna_mt
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CofactorAllocation(Component):
    source = (
        "Q9UI30 PMIDs 18539146 and 20308323 support N6AMT1-TRMT112 "
        "activity on ETF1. PMID 34669960 supports THUMPD3-TRMT112 "
        "modification of tRNA. Assume one TRMT112 per active heterodimer, "
        "no exchange during a short pulse, 1 T association at unit "
        "concentrations and 3/T shared access. Assembly supplies active "
        "sites without guaranteeing substrate or methyl donor availability."
    )
    cofactor: Stock = reads_amount(U)
    n6amt1: Stock = reads_amount(U)
    thumpd3: Stock = reads_amount(U)
    factor_mt: Stock = reads_amount(U)
    trna_mt: Stock = reads_amount(U)
    ceiling = parameter(3 / T, nonnegative=True)
    sites = share(cofactor, capacity=ceiling * cofactor, grant=proportional)
    first = share(n6amt1, capacity=ceiling * n6amt1, grant=proportional)
    second = share(thumpd3, capacity=ceiling * thumpd3, grant=proportional)
    binding = parameter(1 / (U * T), nonnegative=True)
    for_factor = cycle(rate=binding * cofactor * n6amt1,
                       per_cycle=[move(1, n6amt1, factor_mt), spend(1, cofactor)], publish_extent=True)
    for_trna = cycle(rate=binding * cofactor * thumpd3,
                     per_cycle=[move(1, thumpd3, trna_mt), spend(1, cofactor)], publish_extent=True)


free = cell.stock(cytosol, "free_trmt112", U)
n6amt1 = cell.stock(cytosol, "free_n6amt1", U)
thumpd3 = cell.stock(cytosol, "free_thumpd3", U)
assembly = CofactorAllocation(cofactor=free, n6amt1=n6amt1, thumpd3=thumpd3,
                              factor_mt=factor_mt, trna_mt=trna_mt)
parts: tuple[Component, ...] = (assembly, *(
    rule for subunit in (free, n6amt1, thumpd3) for rule in (
        synthesis(subunit, 0 * U / T, source="Optional free subunit input."),
        degradation(subunit, 0.1 / T, source="Borrow THUMPD3 lifetime of 10 T."),
    )
))
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, n6amt1, thumpd3)}
