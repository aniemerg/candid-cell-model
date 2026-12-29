"""Q03721. PMC2211371 supports PKC-dependent suppression of fast
inactivation of human Kv3.4. Isolate the fully phosphorylated limit:
four serines per gate and four gates per homotetramer. Intermediate
occupancies omitted. Use existing PKC epsilon as a conditional PKC
proxy, without assuming specific isozyme preference.

Compare Na/K pump recovery at fixed depolarization and DAG input
with Kv3.4 versus Kv3.1b. Count 16 ATP transfers per fully modified
channel. Surface states are conserved and each K leaving enters the
finite bath. No replenishment, mark removal or repolarization here.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions.l08_kcnc1 import kinase, dag, atp_c, adp_c, potassium_in, potassium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Kv34Pulse(Component):
    source = (
        "Assume rapid initial opening and competing inactivation or "
        "complete marking. Borrow Kv1.4 fast closure and permeability, "
        "Kv3.1b DAG dependence and unit transfer scale divided by 16 "
        "for completion. Modified channels persist for one window. "
        "Ignore other closure modes. Buffer Mg and protons."
    )
    open_fast: Stock = reads_amount(U)
    sustained: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    activity = parameter((1 / 16) / (U * U * T), nonnegative=True)
    closure = parameter(2 / T, nonnegative=True)
    permeability = parameter(0.1 / (U * T), nonnegative=True)
    _active = enzyme * lipid / (lipid + 0.5 * U)
    mark = cycle(rate=activity * _active * open_fast * donor,
                 per_cycle=[move(1, open_fast, sustained), move(16, donor, spent)], publish_extent=True)
    close = flow(source=open_fast, target=inactive, rate=closure * open_fast)
    efflux = flow(source=inside, target=outside, rate=permeability * (open_fast + sustained) * inside,
                  publish_total=True)


opened, marked, inactive = (
    cell.stock(cytosol, "surface_kv34_" + state, U) for state in ("open", "marked", "inactive")
)
route = Kv34Pulse(open_fast=opened, sustained=marked, inactive=inactive, enzyme=kinase, lipid=dag,
                  donor=atp_c, spent=adp_c, inside=potassium_in, outside=potassium_out)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {opened: 0 * U, marked: 0 * U, inactive: 0 * U}
