"""MAR09942 Human-GEM 2.2.0. Track one intact 6Z,9Z,12Z
cholesteryl ester per modified LDL tracer through MSR1 to LIPA.
Compare C16 capture and NPC2/NPC1 export at fixed receptor supply
as C18:3 input rises. Count sterol through free and bound tracer,
lysosomal ester, released cholesterol and export. Each cleavage
leaves one gamma-linolenate in the lumen. Acid exit unresolved.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l06_lipa_c16 import PalmitateSalvage, ldl
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GammaLinolenateRelease(PalmitateSalvage):
    source = (
        "Select P38571 for acidic lysosomes (macrophage lipoprotein "
        "hydrolysis, PMID 18312718). Assume dilute 0.5/(U T) activity "
        "as for l06_lipa_aa, buffered water and proton. No inference "
        "of acyl selectivity or tracer abundance."
    )


particle = cell.stock(cytosol, "outside_oxldl_c18_3_n6_tracer", U)
bound = cell.stock(cytosol, "msr1_oxldl_c18_3_n6", U)
ester = cell.stock(ldl.lysosome, "cholesteryl_gamma_linolenate", U)
acid = cell.stock(ldl.lysosome, "gamma_linolenate", U)
parts: tuple[Component, ...] = (
    ldl.Scavenging(particle=particle, receptor=ldl.receptor, bound=bound, ester=ester).named("msr1_gla"),
    Access(pool=bound).named("msr1_gla_access"),
    GammaLinolenateRelease(enzyme=ldl.lipa, substrate=ester, sterol=ldl.sterol, acid=acid),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (particle, bound, ester, acid)}
