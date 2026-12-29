"""R-HSA-5696605. Human cell studies PMIDs 24056413 and
20501646 support AR editing by USP12:UAF1:WDR20 and USP26.
Assume the pulse of free enzymes can shuttle to nuclear AR.
Select only DDB2-tagged material, leaving nonproteolytic RNF6
tags distinct. Assume nuclear binding transiently removes enzyme
from cytosolic PHLPP2 or SMAD7. Count one AR, enzyme unit and
chain package per held complex until full release.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l09_dcaf6 import tagged, client
from runs.contributions.l09_dmwd import second as usp12
from runs.contributions.l09_usp26 import enzyme as usp26
from runs.contributions.l09_usp21 import Usp21Hydrolysis
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.nuclear_inventory import cell, nucleus


class ArContact(InhibitorBinding):
    source = "Assume equal 1 T unit encounters and 2 T residence, including nuclear access."


class ArRescue(Usp21Hydrolysis):
    source = "Assume 1/T package removal, water buffered, rapid return of both catalysts."


first, second, packages = (cell.stock(nucleus, name, U) for name in (
    "usp12_uaf1_wdr20_tagged_ar", "usp26_tagged_ar", "ar_detached_packages"))
parts: tuple[Component, ...] = (
    Access(pool=tagged).named("ddb2_tagged_ar_access"),
    *(part for key, enzyme, held in (("usp12", usp12, first), ("usp26", usp26, second)) for part in (
        Access(pool=enzyme).named(key + "_ar_enzyme_access"),
        Access(pool=held).named(key + "_ar_held_access"),
        ArContact(inhibitor=enzyme, partner=tagged, bound=held).named(key + "_ar_contact"),
        ArRescue(occupied=held, enzyme=enzyme, site=client, returned=packages).named(key + "_ar_rescue"),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (first, second, packages)}
