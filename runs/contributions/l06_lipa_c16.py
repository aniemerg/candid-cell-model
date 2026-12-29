"""Compare ER sterol arrival after separate dilute C16 and C18:1
modified LDL tracer pulses. Each particle carries one tracked ester.
Count a single sterol through free particle, bound, lysosomal ester,
free cholesterol and export. Released C16 joins PPT1-derived acid.
No inference that ER SOAT1 product itself enters this pathway.
"""
from cellmodel import Component, Quantity, Stock, U, cycle, form, move, reads_amount
from runs.contributions.l09_ppt1 import lipid
from runs.contributions.l09_turnover import Access
from runs.contributions import l11_msr1 as ldl
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PalmitateSalvage(Component):
    source = (
        "Human-GEM MAR03545 P38571. PMID 18312718 human macrophage "
        "lipoprotein ester hydrolysis. Assume equal access and dilute "
        "LIPA coefficient 0.5/(U T) for C16 and C18:1, acidic lumen "
        "and buffered water and proton. Keep l11_msr1 replacement. "
        "Total hepatocyte half-lives 28.1 and 28.5 h (PMID 29449567) "
        "do not calibrate active macrophage enzyme lifetime."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    sterol: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    cleave = cycle(rate=ldl.salvage.activity * enzyme * substrate,
                   per_cycle=[move(1, substrate, sterol), form(1, acid)], publish_extent=True)


particle = cell.stock(cytosol, "outside_oxldl_c16_tracer", U)
bound = cell.stock(cytosol, "msr1_oxldl_c16", U)
ester = cell.stock(ldl.lysosome, "cholesteryl_palmitate", U)
parts: tuple[Component, ...] = (
    ldl.Scavenging(particle=particle, receptor=ldl.receptor, bound=bound, ester=ester).named("msr1_c16"),
    Access(pool=ldl.receptor).named("surface_msr1_access"),
    Access(pool=bound).named("msr1_c16_access"),
    PalmitateSalvage(enzyme=ldl.lipa, substrate=ester, sterol=ldl.sterol, acid=lipid),
)
start: dict[Stock, Quantity] = {particle: 0 * U, bound: 0 * U, ester: 0 * U}
