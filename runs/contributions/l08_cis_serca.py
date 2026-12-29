"""MAR20213. PMID 25511127, targeted aequorin measurements
resolve a SERCA-filled, IP3-sensitive cis-to-medial Golgi pool.
Keep it separate from trans-Golgi SPCA calcium and ER stores.
Choose SERCA2b and IP3R1 as conditional local cohorts. No transfer
of the reported 150–300 µM calcium concentration to amount units.

Compare free calcium for SPCA1 and ER recovery with varying IP3
at fixed cis-Golgi pump. Include this lumen in calcium totals,
two Ca per ATP on filling and four subunits per release channel.
Retain the short, fixed receptor cohort of l05_itpr1.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l05_itpr1 import Ip3Release, calcium, ip3
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CisGolgiRecovery(Component):
    source = (
        "Borrow free SERCA2b ATP dependence and 0.25 U calcium midpoint "
        "from l11_tmem64, with 0.2/T maximal turnover at unit ATP. "
        "Assume outward proton buffering and negligible reverse cycling."
    )
    pump: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    half = parameter(0.25 * U, within=(0.001, 1000))
    activity = parameter(0.2 / (U * T), nonnegative=True)
    fill = cycle(rate=activity * pump * atp * free * free / (half * half + free * free),
                 per_cycle=[move(2, free, lumen), move(1, atp, adp), form(1, pi)], publish_extent=True)


active, lumen, single, closed, opened = states = tuple(
    cell.stock(cytosol, "cis_golgi_" + label, U)
    for label in ("serca2b", "calcium", "itpr1_subunit", "itpr1_closed", "itpr1_open")
)
parts: tuple[Component, ...] = (
    CisGolgiRecovery(pump=active, free=calcium, lumen=lumen, atp=atp_c, adp=adp_c, pi=phosphate_c),
    Ip3Release(single=single, closed=closed, opened=opened, ligand=ip3,
               store=lumen, cytoplasm=calcium).named("cis_golgi_release"),
    synthesis(active, 0 * U / T, source="Optional local SERCA2b pulse."),
    degradation(active, 0.02 / T, source="Borrow 50 T ER pump residence."),
)
start: dict[Stock, Quantity] = {stock: 0 * U for stock in states}
