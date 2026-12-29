"""P27449 and PMID 33065002. Human V0 has a c9 c'' ring.
Count ER membrane subunits at the cytosolic face. Start from
a finite cohort of c'' plus the remaining V0 machinery excluding
ATP6AP1/2. Each occupied position retains one ATP6V0C through
export, V1 pairing and subsequent mRAVE cycling. The final ring
feeds l09_atp6ap2.remainder. Compare downstream pump demand
at fixed accessory supply. No isolated c subunit GEF activity.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l09_atp6ap2 import remainder
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RingAddition(Component):
    source = (
        "Assume sequential retention at nine equivalent positions, "
        "borrowing the 1 T unit-input encounter from SectorBiogenesis. "
        "Occupancy index only, assembly order unresolved."
    )
    subunit: Stock = reads_amount(U)
    before: Stock = reads_amount(U)
    after: Stock = reads_amount(U)
    addition = parameter(1 / (U * T), nonnegative=True)
    add = cycle(rate=addition * subunit * before,
                per_cycle=[move(1, before, after), spend(1, subunit)])


subunit = cell.stock(cytosol, "er_atp6v0c", U)
partial = tuple(cell.stock(cytosol, f"er_v0_c_double_prime_with_{i}_c", U) for i in range(9))
parts: tuple[Component, ...] = (
    *(RingAddition(subunit=subunit, before=before, after=after).named(f"v0_c_addition_{i}")
      for i, (before, after) in enumerate(zip(partial, (*partial[1:], remainder)), 1)),
    Access(pool=subunit).named("atp6v0c_access"),
    synthesis(subunit, 0 * U / T, source="Optional ER insertion as for accessory pulse."),
    degradation(subunit, 0.1 / T, source="Borrow 10 T unpaired lifetime from C1."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (subunit, *partial)}
