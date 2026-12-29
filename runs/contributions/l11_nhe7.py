"""Trans-Golgi sodium can support lumen acid loading by NHE7.

In the sodium-rich lumen scenario compare ZnT7 uptake and NCKX5
delivery at fixed TMEM87A and NHE8. Each acid equivalent delivered
returns one sodium to cytosol. No potassium consumption in this mode.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l09_tmem165 import protons
from runs.contributions.l10_mct1 import h_in
from runs.contributions.l10_nak import sodium_in
from runs.contributions.l11_nckx5 import na
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class ProtonLoading(Component):
    source = (
        "Q96T83 PMID 11279194 trans-Golgi localization. Use sodium-only "
        "acid loading from PMID 24767989 surface-expressed NHE7 kinetics "
        "in preference to early dual-cation assignment. Transfer orientation "
        "to the Golgi lumen as a hypothesis for a short downhill pulse. "
        "RHEA:29419 1:1. Borrow NHE8 13 U sodium midpoint and unit "
        "acid-equivalent response with maximal 1/T turnover. No pH inference."
    )
    active: Stock = reads_amount(U)
    cyt_na: Stock = reads_amount(U)
    lumen_na: Stock = reads_amount(U)
    cyt_h: Stock = reads_amount(U)
    lumen_h: Stock = reads_amount(U)
    activity = parameter(1 / T, nonnegative=True)
    half = parameter(13 * U, within=(0.001, 1000))
    transfer = cycle(rate=activity * active * lumen_na / (half + lumen_na) * cyt_h / (1 * U + cyt_h),
                     per_cycle=[move(1, lumen_na, cyt_na), move(1, cyt_h, lumen_h)], publish_extent=True)


active = cell.stock(cytosol, "trans_golgi_active_nhe7", U)
parts: tuple[Component, ...] = (
    ProtonLoading(active=active, cyt_na=sodium_in, lumen_na=na, cyt_h=h_in, lumen_h=protons),
    synthesis(active, 0 * U / T, source="Optional trans-Golgi membrane pulse."),
    degradation(active, 0.1 / T, source="Borrow NHE8 mean 10 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
