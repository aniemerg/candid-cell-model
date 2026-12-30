"""At matched free NAA15 supply vary the catalytic partners and follow
HYPK occupancy and NatA-modified client release. Count one NAA15 in
each new assembled unit. Keep preassembled supplies separate. No direct
folding or chaperone activity is inferred from ribosome association.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l03_naa11 import active as alternative
from runs.contributions.l05_nata import active as canonical
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class NatAssembly(Component):
    source = (
        "Q9BXJ9, PMID 29754825 NAA10-NAA15 structure and PMID 16638120 "
        "NAA11 activity. Model optional NAA11 coexpression only. Use "
        "one auxiliary and one catalytic subunit per active complex, "
        "1 T association at unit inputs with no relative preference, "
        "3/T access including retirement. No dissociation during this "
        "pulse. Existing complexes keep their original turnover owners."
    )
    auxiliary: Stock = reads_amount(U)
    ten: Stock = reads_amount(U)
    eleven: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    ceiling = parameter(3 / T, nonnegative=True)
    shared = share(auxiliary, capacity=ceiling * auxiliary, grant=proportional)
    ten_access = share(ten, capacity=ceiling * ten, grant=proportional)
    eleven_access = share(eleven, capacity=ceiling * eleven, grant=proportional)
    binding = parameter(1 / (U * T), nonnegative=True)
    major = cycle(rate=binding * ten * auxiliary,
                  per_cycle=[move(1, ten, first), spend(1, auxiliary)], publish_extent=True)
    minor = cycle(rate=binding * eleven * auxiliary,
                  per_cycle=[move(1, eleven, second), spend(1, auxiliary)], publish_extent=True)


naa15 = cell.stock(cytosol, "free_naa15", U)
naa10 = cell.stock(cytosol, "free_naa10", U)
naa11 = cell.stock(cytosol, "free_naa11", U)
assembly = NatAssembly(auxiliary=naa15, ten=naa10, eleven=naa11, first=canonical, second=alternative)
parts: tuple[Component, ...] = (assembly, *(
    rule for protein in (naa15, naa10, naa11) for rule in (
        synthesis(protein, 0 * U / T, source="Optional unassembled pulse."),
        degradation(protein, 0.1 / T, source="Borrow assembled NatA 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {s: 0 * U for s in (naa15, naa10, naa11)}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_naa15 = measured_lifetime("NAA15", naa15)
parts = life_naa15.renew(parts)
start.update(life_naa15.start)
