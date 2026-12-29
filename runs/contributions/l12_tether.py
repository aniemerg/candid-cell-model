"""R-HSA-9969148. PMID 29514928 and PMC5921573 support I1
head positioning by FAP43/FAP44 in motile cilia. Transfer to one
optional human tether per delivered I1. Use one chain of each as
a minimal functional pair. Keep untethered docking possible.

Compare entry into the active arm pool across CFAP44 availability
at equal IFT delivery. Count one of each tether chain per pair or
occupied position. Occupied tracks attachment history through this
short pulse. The motor ledger alone counts installed heads.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_i1 import arrived
from runs.contributions.l12_spokes import motor
from runs.nuclear_inventory import cell


class HeadPosition(Component):
    source = (
        "Assume stabilization increases productive installation. "
        "Use 1/(U T) capture like CFAP57 and 0.5/T independent "
        "installation. No direct change in motor ATPase assumed."
    )
    arm: Stock = reads_amount(U)
    tether: Stock = reads_amount(U)
    used: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    docking = parameter(1 / (U * T), nonnegative=True)
    basal = parameter(0.5 / T, nonnegative=True)
    direct = flow(source=arm, target=active, rate=basal * arm)
    position = cycle(rate=docking * arm * tether,
                     per_cycle=[move(1, arm, active), move(1, tether, used)], publish_extent=True)


a, b, pair, used = states = tuple(cell.stock(cilium, key, U) for key in (
    "available_cfap43", "available_cfap44", "i1_tether", "i1_tether_installed",
))
parts: tuple[Component, ...] = (
    SkaPairing(first=a, second=b, pair=pair).named("i1_tether_pair"),
    Access(pool=pair).named("i1_tether_access"),
    Access(pool=arrived).named("i1_arm_access"),
    HeadPosition(arm=arrived, tether=pair, used=used, active=motor),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
