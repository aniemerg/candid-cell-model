"""MAR03589. Compare MSR1 availability for C16 tracer uptake and
common NPC transfer during a C20:4 ester pulse. Count labeled sterol
through intact, captured and delivered ester plus released sterol.
Retain released acid in lysosomes, separate from ALOX12 substrate.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l06_lipa_c16 import PalmitateSalvage, ldl
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ArachidonateSalvage(PalmitateSalvage):
    source = (
        "Human-GEM MAR03589 P38571. Assume intact ester remains "
        "accessible after uptake, one unoxidized C20:4 tracer per "
        "particle. Transfer C16 LIPA 0.5/(U T) dilute coefficient "
        "under acidic conditions with water and protons buffered."
    )


particle = cell.stock(cytosol, "outside_oxldl_c20_4_tracer", U)
bound = cell.stock(cytosol, "msr1_oxldl_c20_4", U)
ester = cell.stock(ldl.lysosome, "cholesteryl_arachidonate", U)
acid = cell.stock(ldl.lysosome, "arachidonate", U)
parts: tuple[Component, ...] = (
    ldl.Scavenging(particle=particle, receptor=ldl.receptor, bound=bound, ester=ester).named("msr1_c20_4"),
    Access(pool=bound).named("msr1_c20_4_access"),
    ArachidonateSalvage(enzyme=ldl.lipa, substrate=ester, sterol=ldl.sterol, acid=acid),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (particle, bound, ester, acid)}
