"""Reactome R-HSA-3769392. PMID 18573912 supports phosphorylated
Chibby, 14-3-3 and beta-catenin partitioning together. Assume access
to the KDM2A-eligible nuclear fraction. Capture removes a YWHAZ unit
from FOXO3 export. Released CTNNB1 can rebind CDH1 or reenter nuclei.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l04_foxo3 import ywhaz
from runs.contributions.l05_xpot import ran_gtp, gap, ran_gdp, phosphate_c
from runs.contributions.l06_ank3 import beta
from runs.contributions.l09_kdm2a import client
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class ChibbyExport(Component):
    source = (
        "Assume productive capture and export at unit inputs over 1 T "
        "each. Borrow XPOT RanGAP scale. Hydrolysis returns XPO1 rapidly. "
        "Assume 2 T cytosolic complex lifetime before dissociation and "
        "rapid YWHAZ and Chibby return. No ongoing Chibby activation."
    )
    nuclear: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    adapter: Stock = reads_amount(U)
    triple: Stock = reads_amount(U)
    exportin: Stock = reads_amount(U)
    ran: Stock = reads_amount(U)
    arrived: Stock = reads_amount(U)
    gap: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    transit = parameter(1 / (U * U * T), nonnegative=True)
    hydrolysis = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=capture * nuclear * scaffold * adapter,
                 per_cycle=[move(1, nuclear, triple), spend(1, scaffold), spend(1, adapter)])
    export = cycle(rate=transit * triple * exportin * ran,
                   per_cycle=[move(1, triple, arrived), spend(1, exportin), spend(1, ran)],
                   publish_extent=True)
    unload = cycle(rate=hydrolysis * gap * arrived,
                   per_cycle=[move(1, arrived, held), form(1, exportin), form(1, gdp), form(1, pi)])
    dissociate = cycle(rate=release * held,
                       per_cycle=[move(1, held, beta), form(1, scaffold), form(1, adapter)],
                       publish_extent=True)


cby = cell.stock(nucleus, "phospho_cby1", U)
triple = cell.stock(nucleus, "cby1_ywhaz_ctnnb1", U)
xpo1 = cell.stock(nucleus, "available_xpo1", U)
arrived = cell.stock(cytosol, "xpo1_ran_cby1_ywhaz_ctnnb1", U)
held = cell.stock(cytosol, "cby1_ywhaz_ctnnb1", U)
route = ChibbyExport(nuclear=client, scaffold=cby, adapter=ywhaz, triple=triple, exportin=xpo1,
                     ran=ran_gtp, arrived=arrived, gap=gap, gdp=ran_gdp, pi=phosphate_c,
                     held=held, beta=beta)
parts: tuple[Component, ...] = (
    route, Access(pool=client).named("nuclear_ctnnb1_access"), Access(pool=ywhaz).named("ywhaz_access"),
)
# Closed carrier pulse. Supply phospho-Chibby to engage this route.
start: dict[Stock, Quantity] = {cby: 0 * U, triple: 0 * U, xpo1: 1 * U, arrived: 0 * U, held: 0 * U}
