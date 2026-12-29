"""Q96MR6. PMID 32764743 connects CFAP57 to human motile cilia.
PMC6761771 reports reduced d and g densities on selected algal
doublets. Transfer the d dependency to a subset of human 96 nm
repeats carrying N-DRC. Model one CFAP57 position per such repeat
after the DNAH7 step, an assumed timing without direct N-DRC binding.
Keep l01_dnah1 insertion for positions with implicit docking factors.

At fixed delivered DNAH1 vary CFAP57 and compare installation timing
and motor demand. Decorated and filled each retain one installed
N-DRC repeat and one CFAP57. DNAH7 is already in the motor ledger.
Each completion adds just the new d arm and remains occupied even
after motor retirement. No second transport charge.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_dnah1 import arrived
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l12_ccdc39 import installed
from runs.contributions.l12_spokes import motor
from runs.nuclear_inventory import cell


class DistalArmDock(Component):
    source = __doc__
    repeat: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    decorated: Stock = reads_amount(U)
    arm: Stock = reads_amount(U)
    filled: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    # Match CCDC39 arm recruitment at unit sites. Assume 2 T
    # escape from unfilled sites and two unit demands per T.
    limit = parameter(2 / T, nonnegative=True)
    sites = share(decorated, capacity=limit * decorated, grant=proportional)
    access = share(arm, capacity=limit * arm, grant=proportional)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    target = cycle(rate=bind * repeat * adaptor,
                   per_cycle=[move(1, repeat, decorated), spend(1, adaptor)])
    detach = cycle(rate=off * decorated,
                   per_cycle=[move(1, decorated, repeat), form(1, adaptor)])
    install = cycle(rate=bind * decorated * arm, publish_extent=True,
                    per_cycle=[move(1, decorated, filled), move(1, arm, active)])


adaptor = cell.stock(cilium, "available_cfap57", U)
decorated = cell.stock(cilium, "ndrc_repeat_cfap57", U)
filled = cell.stock(cilium, "ndrc_repeat_cfap57_used_d_site", U)
parts: tuple[Component, ...] = (
    DistalArmDock(repeat=installed, adaptor=adaptor, decorated=decorated, arm=arrived,
                  filled=filled, active=motor),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (adaptor, decorated, filled)}
