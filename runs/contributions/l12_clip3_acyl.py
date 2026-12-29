"""Q96DZ5 PMID 24001771. Select the C534/C535 pair and the
DHHC17-dependent component of CLIP3 plasma membrane association
in adipocytes. Use the existing active Golgi enzyme with neuronal
clients absent. Assume both sites filled before delivery, with no
assigned order or deacylation during this pulse.

Replace direct membrane preload with Golgi-accessible CLIP3.
Compare AS160 engagement and palmitoyl-CoA use at fixed AKT2.
Count one transferred chain on intermediate and two on completed,
membrane and AKT2-bound forms. Each transfer returns one CoA.
"""
from cellmodel import Component, Quantity, Stock, U, cycle, flow, move, reads_amount
from runs.contributions.l11_zdhhc17 import active, route, acyl_c, coa
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_clip3 import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ClipMaturation(Component):
    source = (
        "Borrow SNAP25 transfer 1/(U² T) per exposed site step "
        "and 0.5/T effective Golgi to surface delivery. Assume "
        "low occupancy and lump DHHC autoacylation into transfer."
    )
    enzyme: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    double: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    first = cycle(rate=route.activity * enzyme * cargo * donor,
                  per_cycle=[move(1, cargo, single), move(1, donor, released)])
    second = cycle(rate=route.activity * enzyme * single * donor,
                   per_cycle=[move(1, single, double), move(1, donor, released)])
    transit = flow(source=double, target=surface, rate=route.transit * double, publish_total=True)


cargo, single, double = states = tuple(cell.stock(cytosol, "golgi_clip3_" + key, U)
                                      for key in ("unmodified", "one_palmitate", "two_palmitates"))
parts: tuple[Component, ...] = (
    ClipMaturation(enzyme=active, cargo=cargo, single=single, double=double,
                   surface=free, donor=acyl_c, released=coa),
    # l01_zdhhc13_clip3 holds the same unmodified pool on zDHHC13.
    Access(pool=cargo).named("golgi_unmodified_clip3_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
