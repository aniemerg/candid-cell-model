"""Resolve the CFAP74 allotment upstream of ciliary C1d sensing.

Q9C0B2 and Reactome R-HSA-9997941. PMC4569307 discusses the
algal FAP46/54/74/221 complex and mouse CFAP54 dependence. Transfer
the partnership to the human motile cilium, leaving WDR93 permissive.
Use a matched CFAP46/54 input without inferring a stable isolated
dimer or absolute copy count per axonemal repeat.

Replace direct l12_cfap221 partner input. Vary CFAP74 at fixed
CFAP221 and compare STK36 occupancy and calmodulin capture.
Each complete partner set and each downstream state retains one
allotment of CFAP74 plus one matched CFAP46/54 set.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l12_cfap221 import C1dAssembly, CentralAccess, partners, cilium
from runs.nuclear_inventory import cell


class ProximalSet(C1dAssembly):
    source = (
        "Use C1d effective association 1/(U T) and 10 T residence. "
        "Assume dissociation requires prior CFAP221 release."
    )


other = cell.stock(cilium, "cfap46_54_sets", U)
free = cell.stock(cilium, "free_cfap74", U)
parts: tuple[Component, ...] = (
    CentralAccess(pool=partners).named("cfap74_partner_access"),
    ProximalSet(segment=other, partner=free, complex_pool=partners),
)
start: dict[Stock, Quantity] = {other: 0 * U, free: 0 * U}
