"""CPX-8687 roster (ECO:0005546, paralogy) proposes one each of
SCN11A, SCN3B and SCN4B. HEK293 expression of human Nav1.9
(PMID 27556810) supports slow activation and inactivation with
different beta partners. Assume this ordering for the proposed
variant. No kinetic calibration or inference of tissue abundance.

Supply finite chain cohorts. Pool assembly and surface delivery delays
separately. At a fixed permissive potential assume 1 T each for assembly
at unit stocks, delivery and opening, 4 T before inactivation and 8 T
recovery. Represent persistent inward drive as in l01_trpc15. At 1 U
open and 3 U outside, choose 0.3 U/T comparable to the shared pump.
No voltage feedback. Each assembled state retains all three partners."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from cellmodel import flow
from runs.contributions.l10_nak import sodium_in, sodium_out


class Nav19Delivery(Component):
    source = __doc__
    alpha: Stock = reads_amount(U)
    beta3: Stock = reads_amount(U)
    beta4: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    refractory: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    association = parameter(1 / (U * U * T), nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    activation = parameter(1 / T, nonnegative=True)
    inactivation = parameter(0.25 / T, nonnegative=True)
    recovery = parameter(0.125 / T, nonnegative=True)
    conductance = parameter(0.1 / (U * T), nonnegative=True)
    assemble = cycle(
        rate=association * alpha * beta3 * beta4,
        per_cycle=[spend(1, alpha), spend(1, beta3), spend(1, beta4), form(1, assembled)],
    )
    arrive = flow(source=assembled, target=closed, rate=transit * assembled)
    activate = flow(source=closed, target=opened, rate=activation * closed)
    inactivate = flow(source=opened, target=refractory, rate=inactivation * opened)
    recover = flow(source=refractory, target=closed, rate=recovery * refractory)
    influx = flow(source=outside, target=inside, rate=conductance * opened * outside,
                  publish_total=True)


alpha = cell.stock(cytosol, "scn11a", U)
beta3 = cell.stock(cytosol, "scn3b", U)
beta4 = cell.stock(cytosol, "scn4b", U)
assembled = cell.stock(cytosol, "cpx8687_in_transit", U)
closed = cell.stock(cytosol, "cpx8687_closed", U)
opened = cell.stock(cytosol, "cpx8687_open", U)
refractory = cell.stock(cytosol, "cpx8687_inactive", U)
reaction = Nav19Delivery(
    alpha=alpha,
    beta3=beta3,
    beta4=beta4,
    assembled=assembled,
    closed=closed,
    opened=opened,
    refractory=refractory,
    outside=sodium_out,
    inside=sodium_in,
)
parts: tuple[Component, ...] = (reaction, )
start: dict[Stock, Quantity] = {
    alpha: 0 * U,
    beta3: 0 * U,
    beta4: 0 * U,
    assembled: 0 * U,
    closed: 0 * U,
    opened: 0 * U,
    refractory: 0 * U,
}
