"""Optional noncardiac ER calcium uptake.

For a noncardiac comparison omit the cardiac SERCA2a cohort and its
l10_serca.supply rate in both arms. Leave the cardiac SR store empty.
Reuse only cytosolic calcium, ATP, ADP and phosphate. Supply SERCA2b
and compare matched calcium pulses with and without free TMEM64.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount,
    share, spend,
)
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class NoncardiacRecovery(Component):
    source = (
        "Q6YI46 row 876490 IBA. PMC3569742 mouse osteoclast lineage "
        "supports TMEM64 association and enhanced SERCA2 activity. "
        "Assume human ER SERCA2b, no PLN. PMC3370172 motivates higher "
        "affinity and lower maximal rate than 2a. Illustratively halve "
        "both uninhibited l10_serca midpoint and turnover. Assume one "
        "regulator per pump, 1 T dissociation and a 50% increase in "
        "turnover while associated. Ideal two Ca per ATP, buffered H+."
    )
    enzyme: Stock = reads_amount(U)
    regulator: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    er: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    turnover = parameter(0.2 / (U * T), nonnegative=True)
    gain = parameter(1.5, nonnegative=True)
    half = parameter(0.25 * U, within=(0.001, 1000))
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(enzyme, capacity=ceiling * enzyme, grant=proportional)
    bind = cycle(
        rate=association * enzyme * regulator,
        per_cycle=[move(1, enzyme, bound), spend(1, regulator)],
    )
    detach = cycle(
        rate=release * bound, per_cycle=[move(1, bound, enzyme), form(1, regulator)],
    )
    uptake = cycle(
        rate=turnover * (enzyme + gain * bound) * atp * free * free / (half * half + free * free),
        per_cycle=[move(2, free, er), move(1, atp, adp), form(1, pi)], publish_extent=True,
    )


pump = cell.stock(cytosol, "er_active_serca2b", U)
regulator = cell.stock(cytosol, "available_tmem64", U)
bound = cell.stock(cytosol, "tmem64_serca2b", U)
stored = cell.stock(cytosol, "er_lumen_pulse_calcium", U)
transport = NoncardiacRecovery(
    enzyme=pump, regulator=regulator, bound=bound, free=calcium, er=stored,
    atp=atp_c, adp=adp_c, pi=phosphate_c,
)
supply = synthesis(pump, 0 * U / T, source="Optional noncardiac pump delivery only.")
loss = degradation(pump, 0.02 / T, source="Borrow 50 T lifetime for free pump, bound protected.")
class SharedDraw(Component):
    source = (
        "Default added so competing draws on one pool have a published split: "
        "proportional grants under two pool turnovers per T. Illustrative "
        "and replaceable. It binds only when combined demand exceeds it."
    )
    pool: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=ceiling * pool, grant=proportional)


parts: tuple[Component, ...] = (transport, supply, loss,
    SharedDraw(pool=stored).named("cytosol_er_lumen_pulse_calcium_shared_draw"))
start: dict[Stock, Quantity] = {s: 0 * U for s in (pump, regulator, bound, stored)}
