"""Ventricular MYL2 sites buffer the same Ca pulse that exposes thin filaments.

These are binding sites on the pre-existing cardiac heads. Count no new
heads. Approximate their reference abundance by a fixed site capacity for
the short pulse, ignoring l01_cardiac's slow (100 T) motor renewal. A
MYL3-paused head still carries its regulatory light chain.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_cardiac import calcium
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RegulatoryLightChainBuffer(Component):
    source = (
        "R03 P10916 row 160452 (IDA, PMID 11102452): human cardiac "
        "regulatory light chain binds calcium. PMID 30706179 describes "
        "one competing Mg/Ca site and partial exchange during transients. "
        "Pool free and Mg-bound sites as exchangeable. No direct modulation "
        "of actomyosin kinetics is assigned."
    )
    calcium: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    # Assume net Mg displacement slows capture fourfold relative to the
    # l01_cardiac gate, with the same release time. At sustained 1 U Ca,
    # 20% of the reference sites would carry Ca. No measured rate fit.
    exchange = parameter(0.25 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=exchange * calcium * available,
        per_cycle=[spend(1, calcium), spend(1, available), form(1, occupied)],
    )
    unbind = cycle(
        rate=release * occupied,
        per_cycle=[spend(1, occupied), form(1, calcium), form(1, available)],
    )


available = cell.stock(cytosol, "myl2_exchangeable_sites", U)
occupied = cell.stock(cytosol, "myl2_ca_sites", U)
buffer = RegulatoryLightChainBuffer(calcium=calcium, available=available, occupied=occupied)
parts: tuple[Component, ...] = (buffer,)
# Before the pulse all reference sites are exchangeable. Each occupied
# site contributes one Ca equivalent to the common calcium balance.
start: dict[Stock, Quantity] = {available: 1 * U, occupied: 0 * U}
