"""Compare noncardiac SERCA3 and SERCA2b at matched cytosolic pulses.

Follow l11_tmem64's noncardiac setup. Count free plus ER calcium and
compare l11_clcc1 equilibration at 0.25 U and 1 U starting calcium.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_tmem64 import stored
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LowerAffinityRecovery(Component):
    source = (
        "Q93084 RHEA:18105. Human ATP hydrolysis assay, Fig 1 "
        "doi:10.1152/ajpcell.00650.2008, SERCA3 vs SERCA2b calcium "
        "midpoints 1.04 vs 0.26 micromolar. Scale existing 0.25 U midpoint "
        "fourfold. Approximate Hill 1.60 by 2 as for SERCA2b. Use the "
        "single-Ca RHEA event as an effective net transport assumption "
        "with slippage, no exact coupling inferred from ATPase data. "
        "Borrow basal SERCA2b ATP turnover and buffer H+ and water."
    )
    pump: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(0.2 / (U * T), nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    uptake = cycle(
        rate=turnover * pump * atp * free * free / (half * half + free * free),
        per_cycle=[move(1, free, lumen), move(1, atp, adp), form(1, pi)], publish_extent=True,
    )


active = cell.stock(cytosol, "er_active_serca3", U)
route = LowerAffinityRecovery(pump=active, free=calcium, lumen=stored, atp=atp_c, adp=adp_c, pi=phosphate_c)
supply = synthesis(active, 0 * U / T, source="Optional noncardiac cohort.")
loss = degradation(active, 0.02 / T, source="Borrow SERCA2b mean lifetime of 50 T.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {active: 0 * U}
