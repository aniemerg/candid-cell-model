"""MAR03551. Compare C16 ester delivery and total cholesterol export
at fixed MSR1 with a second, stearate-labeled particle cohort.
Each captured particle binds one site until release or recycling.
Only cholesterol enters the NPC route. Retain lysosomal C18:0.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l06_lipa_c16 import PalmitateSalvage, ldl
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class StearateSalvage(PalmitateSalvage):
    source = (
        "P38571 MAR03551. Borrow C16 tracer assumptions including "
        "equal particle access, 0.5/(U T) dilute LIPA activity "
        "and buffered acidic lumen. Distinct from ER SOAT1 ester."
    )


particle = cell.stock(cytosol, "outside_oxldl_c18_0_tracer", U)
bound = cell.stock(cytosol, "msr1_oxldl_c18_0", U)
ester = cell.stock(ldl.lysosome, "cholesteryl_stearate", U)
acid = cell.stock(ldl.lysosome, "stearate", U)
parts: tuple[Component, ...] = (
    ldl.Scavenging(particle=particle, receptor=ldl.receptor, bound=bound, ester=ester).named("msr1_c18_0"),
    Access(pool=bound).named("msr1_c18_0_access"),
    StearateSalvage(enzyme=ldl.lipa, substrate=ester, sterol=ldl.sterol, acid=acid),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (particle, bound, ester, acid)}
