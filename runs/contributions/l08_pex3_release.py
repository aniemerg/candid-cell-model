"""Discharge a docked PEX16:PEX19:PEX3 cohort into existing PEX19 traffic.

Reactome R-HSA-9603791, PMID 19114594. The human event extrapolates
from mixed species including rat Pex3. Compare identical docked and
PEX26 message pulses at zero and positive release. Track PEX26 delivery
and diversion, counting one PEX19 apiece in docked, free and PEX26-loaded
states. Each membrane product plus the remaining complex is conserved.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l02_pex19 import free
from runs.contributions.l05_catalase import peroxisome
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell


class Pex3Insertion(Component):
    source = (
        "Assume a single effective 1:1:1 docking unit and concerted "
        "release with the illustrative 1 T PEX26 transit time. Index "
        "membrane states by the peroxisome. No protein turnover during "
        "this short redistribution pulse, as in l02_pex19."
    )
    docked: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    inserted: Stock = reads_amount(U)
    release = parameter(1 / T, nonnegative=True)
    dissociate = cycle(
        rate=release * docked,
        per_cycle=[spend(1, docked), form(1, carrier), form(1, receptor), form(1, inserted)],
        publish_extent=True,
    )


docked = cell.stock(peroxisome, "membrane_pex16_pex19_pex3", U)
pex16 = cell.stock(peroxisome, "membrane_pex16", U)
pex3 = cell.stock(peroxisome, "membrane_pex3", U)
route = Pex3Insertion(docked=docked, carrier=free, receptor=pex16, inserted=pex3)
# l05_pex16_er adds first-order loss beside PEX19:PEX3 docking.
parts: tuple[Component, ...] = (route, Access(pool=pex16).named("membrane_pex16_access"))
# No extra docked cohort by default. Background docking partners remain implicit.
start: dict[Stock, Quantity] = {docked: 0 * U, pex16: 0 * U, pex3: 0 * U}
