"""O00305. PMID 11880487 supports alpha1A association with
beta4 variants in oocytes. Choose a neuronal beta4b-like input
without resolving splice-dependent gating. O00555 supports one
alpha1A, one beta and one processed alpha2delta pair per channel.
Assume access to the Cav2.3 alpha2delta1 pool and compare only
fully partnered channels during a common depolarizing pulse.

At equal alpha1A and alpha1E, vary CACNB4 and compare Cav2.3
delivery and PMCA demand. One beta4 stays with each folded pore,
one alpha2delta1 with each completed pore through inactivation.
Calcium entering the cell leaves the common external bath.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l08_cav23 import Cav23Pulse, auxiliary, bath, calcium
from runs.contributions.l08_cavassembly import CavAssembly, beta
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PqPulse(Cav23Pulse):
    source = (
        "Borrow Cav2.3 1 T conducting lifetime and 1/(U T) permeability "
        "for a controlled comparison. Use the existing folding and transit "
        "law with opening disabled until a depolarizing window is supplied."
    )


pore, folded, assembled, surface, opened, inactive = states = tuple(
    cell.stock(cytosol, "cav21_" + state, U)
    for state in ("cacna1a", "beta4", "beta4_d1", "surface", "open", "inactive")
)
assembly = CavAssembly(pore=pore, beta=beta, auxiliary=auxiliary, folded=folded,
                       assembled=assembled, surface=surface, conducting=opened).named("cav21_assembly")
parts: tuple[Component, ...] = (
    assembly, Access(pool=beta).named("cacnb4_access"),
    PqPulse(opened=opened, inactive=inactive, external=bath, internal=calcium),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
