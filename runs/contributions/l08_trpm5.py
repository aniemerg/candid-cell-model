"""TRPM5 Q9NZQ8 PMID 14634208. Reported activation at 0.3-1 µM
Ca and suppression at higher concentrations motivate fast opening
and slower adaptation. For an assumed 1 µM/U use 0.3 U activation,
1 U inhibitory scale. Compare Na/K pump demand for a step versus
a slow Ca rise of equal amplitude. Ca acts without crossing the pore.
Count all three channel states and each ion in bath plus cytosol.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l08_glut1 import downhill
from runs.contributions.l10_nak import sodium_in, sodium_out, potassium_in, potassium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TransientCation(Component):
    source = (
        "Assume opening at up to 4/T, adaptation at up to 1/T "
        "and slow recovery favored at low Ca. Use equal permeabilities "
        "0.2/(U T), equal volumes and fixed exp(-F Vm/RT)=2. "
        "Ignore channel replacement over one stimulus."
    )
    ready: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    refractory: Stock = reads_amount(U)
    ca: Stock = reads_amount(U)
    ni: Stock = reads_amount(U)
    no: Stock = reads_amount(U)
    ki: Stock = reads_amount(U)
    ko: Stock = reads_amount(U)
    fast = parameter(4 / T, nonnegative=True)
    slow = parameter(1 / T, nonnegative=True)
    bias = parameter(2, within=(0.001, 100))
    permeability = parameter(0.2 / (U * T), nonnegative=True)
    _drive = ca / (0.3 * U + ca)
    _conductance = permeability * opened
    budget = share(opened, capacity=(fast + slow) * opened, grant=proportional)
    activate = flow(source=ready, target=opened, rate=fast * ready * _drive)
    close = flow(source=opened, target=ready, rate=fast * opened * (0.3 * U) / (0.3 * U + ca))
    adapt = flow(source=opened, target=refractory, rate=slow * opened * ca / (1 * U + ca))
    recover = flow(source=refractory, target=ready,
                   rate=0.1 * slow * refractory * (0.3 * U) / (0.3 * U + ca))
    enter_na = flow(source=no, target=ni, rate=_conductance * downhill.of(bias * no, ni), publish_total=True)
    leave_na = flow(source=ni, target=no, rate=_conductance * downhill.of(ni, bias * no), publish_total=True)
    enter_k = flow(source=ko, target=ki, rate=_conductance * downhill.of(bias * ko, ki), publish_total=True)
    leave_k = flow(source=ki, target=ko, rate=_conductance * downhill.of(ki, bias * ko), publish_total=True)


ready, opened, refractory = (
    cell.stock(cytosol, "trpm5_" + state, U) for state in ("ready", "open", "refractory")
)
route = TransientCation(ready=ready, opened=opened, refractory=refractory, ca=calcium,
                        ni=sodium_in, no=sodium_out, ki=potassium_in, ko=potassium_out)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {ready: 0 * U, opened: 0 * U, refractory: 0 * U}
