"""PMID 22252320 supports Integrator-dependent snRNA end formation.
doi:10.1038/s41594-025-01595-5 supports the U1 snRNA export complex.
Apply the same order, stoichiometry and delays to an optional extended
Pol II U4 pulse. U4-specific rates unknown. Stop following downstream
fragments and readthrough at their separate nuclear inventories.
No new polymerase or duplicate cytosolic RNA pulse.

Compare matched U1 and U2 with additional extended U4 for available
Integrator, active PHAX and Gemin5. Count one U4 in each engaged,
transport or downstream assembly state. One CBC and one PHAX travel
with each bound or arriving U4. Return XPO1:Ran to the existing
stripping and hydrolysis path, and PHAX to its four-site reset.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l04_ints11 as cut, l04_phax as route, l04_u4_sm as loading
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


incoming, missed, engaged, product, fragment, bound = (
    cell.stock(nucleus, name, U) for name in (
        "extended_u4", "u4_readthrough", "integrator_u4", "capped_u4_precursor",
        "u4_downstream_product", "cbc_phax_u4",
    )
)
arrived = cell.stock(cytosol, "xpo1_ran_cbc_phax_u4", U)
parts: tuple[Component, ...] = (
    Access(pool=incoming).named("extended_u4_access"),
    cut.SnrnaEndFormation(enzyme=cut.assembly.active, incoming=incoming, shoulder=cut.shoulder,
                          missed=missed, engaged=engaged, product=product,
                          fragment=fragment).named("integrator_u4_cut"),
    route.SnRNAExport(rna=product, cbc=route.cap.free, phax=route.phax, discharged=route.discharged,
                      bound=bound, receptor=route.pore.xpo1, ran=route.pore.ran_gtp, arrived=arrived,
                      ranbp2=route.pore.ranbp2, stripped=route.pore.stripped, delivered=loading.rna).named("phax_u4"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (incoming, missed, engaged, product, fragment, bound, arrived)}
