"""Compare external glutamate clearance at equal GluA3 pulses.

Vary desensitization and follow PMCA response and free EAAT2 substrate.
Count two glutamates per open or desensitized tetramer and conserve
Na and Ca separately. No auxiliary subunits in this comparison.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.contributions.l11_eaat2 import outside
from runs.contributions.l11_pkd1l3 import bath
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Glua3Pulse(Component):
    source = (
        "P42263 RHEA:29671 PMID 17989220. Select GluA3 homotetramers "
        "without edited GluA2. Represent a two-ligand conducting state "
        "and retention through desensitization as the dominant path. "
        "Assume 1/T opening at unit ligand, fourfold faster adaptation "
        "and 2 T recovery with ligand release. Borrow GluA1 Na and "
        "low Ca permeabilities with fixed inward drive, buffered K and "
        "stable protein over this short pulse."
    )
    free: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    refractory: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    ni: Stock = reads_amount(U)
    no: Stock = reads_amount(U)
    ci: Stock = reads_amount(U)
    co: Stock = reads_amount(U)
    activation = parameter(1 / (U * U * T), nonnegative=True)
    desensitization = parameter(4 / T, nonnegative=True)
    recovery = parameter(0.5 / T, nonnegative=True)
    sodium = parameter(0.1 / (U * T), nonnegative=True)
    calcium_rate = parameter(0.025 / (U * T), nonnegative=True)
    bind = cycle(rate=activation * free * ligand * ligand,
                 per_cycle=[move(1, free, opened), spend(2, ligand)])
    adapt = flow(source=opened, target=refractory, rate=desensitization * opened)
    restore = cycle(rate=recovery * refractory, per_cycle=[move(1, refractory, free), form(2, ligand)])
    na = flow(source=no, target=ni, rate=sodium * opened * no, publish_total=True)
    ca = flow(source=co, target=ci, rate=calcium_rate * opened * co, publish_total=True)


free, opened, refractory = (
    cell.stock(cytosol, "gria3_" + name, U) for name in ("free", "open", "desensitized")
)
route = Glua3Pulse(free=free, opened=opened, refractory=refractory, ligand=outside,
                   ni=sodium_in, no=sodium_out, ci=calcium, co=bath)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {free: 0 * U, opened: 0 * U, refractory: 0 * U}
