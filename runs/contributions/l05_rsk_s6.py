"""An ERK-responsive p90 RSK cohort partitions 40S and nuclear demand.

OPM-P01133-P62753 names an upstream stimulus. PMID 17360704 supports
RPS6 Ser235/236 phosphorylation by RSK and increased cap association.
Select Ser235 as one tracked site in the existing single-phosphate
RPS6 cohort. Use the same ERK response as l06_rsk_riok2 and l05_fgf19,
which owns eIF4B transfer. PMID 30126195 supports nuclear trafficking
after EGF. One way transit supplies the METTL1 regulator.

At equal kinase input vary free 40S and compare eIF4B reserve release,
nuclear arrival and small subunit reservation. Each captured RSK holds
one 40S until the ATP-dependent transfer."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l05_mettl1_s27 import rsk as nuclear
from runs.contributions.l05_processome import mature
from runs.contributions.l06_rsk_riok2 import rsk as active, erk
from runs.contributions.l06_s6k2_rps6 import marked
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RskAllocation(Component):
    source = (
        "Borrow S6K2 encounter and transfer scales, 1/T at unit inputs. "
        "Assume 2 T mean nuclear transit and 2/T free factor allocation "
        "across 40S capture, transit and turnover."
    )
    kinase: Stock = reads_amount(U)
    small: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(kinase, capacity=ceiling * kinase, grant=proportional)
    association = parameter(1 / (U * T), nonnegative=True)
    modification = parameter(1 / (U * T), nonnegative=True)
    transit = parameter(0.5 / T, nonnegative=True)
    _active = kinase * signal / (0.1 * U + signal)
    capture = cycle(rate=association * _active * small, per_cycle=[spend(1, kinase), move(1, small, bound)])
    s6 = cycle(rate=modification * bound * atp,
               per_cycle=[move(1, bound, marked), form(1, kinase), move(1, atp, adp)], publish_extent=True)
    enter = flow(source=kinase, target=nuclear, rate=transit * _active, publish_total=True)


bound = cell.stock(cytosol, "p90_rsk_bound_40s", U)
route = RskAllocation(kinase=active, small=mature, bound=bound, marked=marked,
                      signal=erk, nuclear=nuclear, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {bound: 0 * U}
