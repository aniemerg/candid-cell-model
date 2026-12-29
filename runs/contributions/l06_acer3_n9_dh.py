"""Human-GEM 2.2.0 MAR20079 (CC BY 4.0), RHEA:45361.
At fixed KDSR input compare C16 acylation and sphinganine
recovery as the C20:1 donor varies. One CoA is released by
CERS4, one free acid by ACER3. DEGS2 retains the acyl chain
and uses one O2 and two ferrous b5 per oxidation.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l06_acer3_n9 as n9, l06_acer3_phyto as branch
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MonoenePartition(branch.ArachidonoylPartition):
    source = (
        "Q6QHC5. Borrow 20:4 DEGS2 dilute rates at C20:1 "
        "as an illustrative common partition by chain length."
    )


dihydro = cell.stock(cytosol, "er_dihydroceramide_c20_1", U)
phyto = cell.stock(cytosol, "er_phytoceramide_c20_1", U)
parts: tuple[Component, ...] = (
    n9.C20Transfer(synthase=n9.active, acyl=n9.donor, base=n9.er.base, product=dihydro,
                   coa=n9.coa).named("c20_1_dihydro_transfer"),
    n9.GondoateRelease(enzyme=n9.er.active, substrate=dihydro, sphingoid=n9.er.base,
                       acyl=n9.acid).named("er_c20_1_dihydro_release"),
    MonoenePartition(enzyme=branch.deg.active, substrate=dihydro, conventional=n9.ceramide,
                     phyto=phyto, donor=branch.reduced, spent=branch.oxidized, gas=branch.oxygen),
    Access(pool=dihydro).named("er_c20_1_dihydro_access"),
)
start: dict[Stock, Quantity] = {dihydro: 0 * U, phyto: 0 * U}
