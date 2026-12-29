"""PMID 22252320, doi:10.1038/s41594-025-01595-5. U4 is a
Pol II snRNA. Assign the same processing and export kinetics as
U1. Count INTS9 in the shared active module, with catalysis by
INTS11. Use extended capped RNA instead of the corresponding
exported pulse. One cleavage gives one U4 and one downstream
fragment. Count readthrough separately. Compare INTS9 at matched
INTS11 and shoulder for U4 handoff, U1 competition and SNU13 use.
Each transit reserves CBC and phosphorylated PHAX, then XPO1 and
Ran-GTP through release. Use the common recovery pathways.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l04_ints11 as processing, l04_phax as export, l04_u4_sm as assembly
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


def snrna_delivery(name, destination):
    incoming, engaged, missed, fragment, capped, bound = nuclear = tuple(
        cell.stock(nucleus, name + "_" + suffix, U)
        for suffix in ("extended_capped", "integrator_bound", "missed_cut", "cut_fragment",
                       "phax_eligible", "cbc_phax")
    )
    arrived = cell.stock(cytosol, name + "_xpo1_ran_cbc_phax", U)
    routes = (
        Access(pool=incoming).named(name + "_integrator_access"),
        processing.SnrnaEndFormation(enzyme=processing.assembly.active, shoulder=processing.shoulder,
                                     incoming=incoming, missed=missed, engaged=engaged,
                                     product=capped, fragment=fragment).named(name + "_integrator_processing"),
        export.SnRNAExport(rna=capped, cbc=export.cap.free, phax=export.phax, discharged=export.discharged,
                           bound=bound, receptor=export.pore.xpo1, ran=export.pore.ran_gtp, arrived=arrived,
                           ranbp2=export.pore.ranbp2, stripped=export.pore.stripped,
                           delivered=destination).named(name + "_phax_export"),
    )
    return routes, {s: 0 * U for s in (*nuclear, arrived)}


parts: tuple[Component, ...]
start: dict[Stock, Quantity]
parts, start = snrna_delivery("u4", assembly.rna)
