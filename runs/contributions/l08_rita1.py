"""Q96K30, PMID 21102556. RITA1 binds RBP-J and shuttles by
an export-sensitive pathway in human cells. Assume XPO1-mediated
coexport with RanGTP, and transient cytosolic retention of the pair.
Tubulin association is not required in this approximation.

Study only the existing low-Notch, PTOV1-competent RBPJ cohort.
Compare HES1 and HEY1 promoter occupancy at fixed PTOV1. Withdrawal
can relieve repression here. No inference about active Notch targets.
Count one RBPJ and one RITA1 per complex including the arrived state,
which also holds one XPO1 and RanGTP until RanBP2-mediated release.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l08_cby1 as pore
from runs.contributions.l07_ptov1 import rbpj
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class RbpjExit(Component):
    source = (
        "Assume 1 T association at unit partners and 2 T mean residence "
        "as for PTOV1. Borrow CBY1 transit and stripping scales. Stop "
        "before reimport. Retain promoter-bound RBPJ until it dissociates."
    )
    adaptor: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    ran: Stock = reads_amount(U)
    arrived: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    stripped: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    transit = parameter(1 / (U * U * T), nonnegative=True)
    removal = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=association * adaptor * client,
                 per_cycle=[spend(1, adaptor), spend(1, client), form(1, pair)])
    detach = cycle(rate=release * pair,
                   per_cycle=[spend(1, pair), form(1, adaptor), form(1, client)])
    carry = cycle(rate=transit * pair * receptor * ran,
                  per_cycle=[move(1, pair, arrived), spend(1, receptor), spend(1, ran)],
                  publish_extent=True)
    strip = cycle(rate=removal * arrived * scaffold,
                  per_cycle=[move(1, arrived, held), form(1, stripped)], publish_extent=True)


adaptor = cell.stock(nucleus, "available_rita1", U)
pair = cell.stock(nucleus, "rita1_rbpj", U)
arrived = cell.stock(cytosol, "xpo1_ran_gtp_rita1_rbpj", U)
held = cell.stock(cytosol, "exported_rita1_rbpj", U)
route = RbpjExit(adaptor=adaptor, client=rbpj, pair=pair, receptor=pore.xpo1,
                 ran=pore.ran_gtp, arrived=arrived, scaffold=pore.ranbp2,
                 stripped=pore.stripped, held=held)
parts: tuple[Component, ...] = (route, Access(pool=pair).named("rita1_rbpj_access"))
start: dict[Stock, Quantity] = {s: 0 * U for s in (adaptor, pair, arrived, held)}
