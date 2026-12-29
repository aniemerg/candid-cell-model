"""Q9NPA8, human GANP:ENY2 structure (PMCID PMC3378895).
Resolve two ENY2 encounters on one supplemental GANP allotment
including PCID2, DSS1 and centrin. Assume ordered binding of equal
kinetic strength and stable incorporation after the second encounter.
The original TREX-2 pool already contains its ENY2. Count one unit
per partial scaffold, two per complete or RNA-carrying TREX-2 and
one in the existing SAGA deubiquitinase. Do not treat free cytosolic
ENY2 as directly accessible before nuclear import.

Compare 0 and 0.5 U supplemental scaffold at matched ENY2 and
minor RNA for H2B deubiquitination versus pore delivery. No
promoter specificity or direct histone acetylation is inferred.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions import l07_eny2 as saga, l04_trex as transport
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class GanpCompletion(Component):
    source = "Borrow 1 T unit ENY2 encounter time and first-site release from nuclear SAGA."
    partial: Stock = reads_amount(U)
    subunit: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    finish = cycle(rate=binding * partial * subunit,
                   per_cycle=[move(1, partial, carrier), spend(1, subunit)], publish_extent=True)


ganp = cell.stock(nucleus, "ganp_before_eny2", U)
partial = cell.stock(nucleus, "ganp_one_eny2", U)
parts: tuple[Component, ...] = (
    saga.Eny2Binding(available=saga.nuc, complex_site=ganp, recruited=partial).named("ganp_first_eny2"),
    Access(pool=partial).named("ganp_one_eny2_access"),
    GanpCompletion(partial=partial, subunit=saga.nuc, carrier=transport.free),
)
start: dict[Stock, Quantity] = {ganp: 0 * U, partial: 0 * U}
