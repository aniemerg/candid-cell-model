"""PMID 20861839. Human symplekin N-terminal domain associates
with SSU72 and stimulates CTD phosphatase activity. Resolve a
supplemental 1:1 assembly from the same free nuclear scaffold used
by the cleavage core. Model the stimulated contribution only. Assume
separate allotments after engagement, with no exchange until loss
of the active unit. Simultaneous engagement remains unresolved.

At fixed SYMPK with a positive PNUTS pause fraction, compare free
SSU72 inputs for return of Pol II and FOS cleavage. Count one SYMPK
in each active SSU72 unit, including the baseline complex supply
and its retirement. One successful engagement transfers one SSU72.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions import l04_core_cpa as core, l04_ssu72 as termination
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class SymplekinAllocation(Component):
    source = "Borrow 1 T unit-input capture from the competing CPSF assembly step."
    free: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    assemble = cycle(rate=capture * free * scaffold,
                     per_cycle=[move(1, free, active), spend(1, scaffold)], publish_extent=True)


free = cell.stock(nucleus, "free_nuclear_ssu72", U)
parts: tuple[Component, ...] = (
    synthesis(free, 0 * U / T, source="Optional free nuclear SSU72 input."),
    degradation(free, 0.1 / T, source="Match complex 10 T lifetime."),
    Access(pool=free).named("free_ssu72_access"),
    SymplekinAllocation(free=free, scaffold=core.scaffold, active=termination.active),
)
start: dict[Stock, Quantity] = {free: 0 * U}
