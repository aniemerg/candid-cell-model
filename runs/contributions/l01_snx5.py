"""Alternate SNX1:SNX5 sorting units use the same endosomal motor route.

Q9Y5X3. PMID 31576058 supports alternative ESCPE-1 subunits and
PMID 19619496 supports p150-glued association with SNX5 and SNX6.
Use the same optional cargo overlap with VPS26B as l12_dctn1. Keep
the two heterodimers distinct through delivery and motor release.

At fixed SNX1 and SNX6 vary SNX5. Compare SNX6 carrier availability
and combined delivery. Each SNX5 unit retains one SNX1 and one SNX5
through packaging and transport. Add both carrier states to VPS26B
and cargo totals. Only traveling holds dynein and dynactin.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_snx6 import EndosomalHeterodimer, one
from runs.contributions.l09_turnover import Access
from runs.contributions import l12_dctn1 as route
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AlternateReturn(route.EndosomeReturn):
    source = (
        "Match SNX6 1 T packaging at unit inputs, 2 T carrier residence, "
        "unit motor loading and one ATP per trip at 1 U track midpoint."
    )


five, unit, carrier, traveling = (cell.stock(cytosol, label, U) for label in (
    "endosomal_free_snx5", "endosomal_snx5_units", "snx5_vps26b_cargo", "snx5_vps26b_dynein_dynactin",
))
parts: tuple[Component, ...] = (
    Access(pool=one).named("endosomal_snx1_access"),
    Access(pool=unit).named("snx1_snx5_access"),
    Access(pool=carrier).named("snx5_carrier_access"),
    EndosomalHeterodimer(receptor=one, sites=five, occupied=unit).named("snx1_snx5_pair"),
    AlternateReturn(selected=route.held, nexin=unit, carrier=carrier, motor=route.dynein,
                    scaffold=route.dynactin, traveling=traveling, lattice=route.polymer,
                    coat=route.free, ready=route.mobile, atp=route.atp_c, adp=route.adp_c,
                    pi=route.phosphate_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (five, unit, carrier, traveling)}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=five).named("bl_l01_snx5_five_access"),
)
