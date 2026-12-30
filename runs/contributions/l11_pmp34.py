"""A test of indirect ATP support by peroxisomal counter-exchange.

Preload peroxisomal AMP instead of ATP in the l02_lonp2 client pulse.
Incoming ADP can support that module's anonymous ATP exchange. Compare
fragments with and without SLC25A17 activity. No ATP transport attributed
to SLC25A17. Include AMP with ADP and ATP in both adenylate balances.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_lonp2 import adp as local_adp
from runs.contributions.l05_catalase import peroxisome
from runs.contributions.l05_dtd1 import amp
from runs.contributions.l10_exchange import adp_c
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class PeroxisomalCounterExchange(Component):
    source = (
        "R03 O43808 rows 50364, 50370, 50389-93 (IDA). PMID 22185573, "
        "reconstituted human SLC25A17 transports AMP and less efficiently "
        "ADP. Prefer these over the indirect ATP annotation 50357 (IGI). "
        "Hypothesize net 1:1 AMP export for ADP uptake during a lumenal "
        "AMP pulse. Approximate low-load transport without competing CoA "
        "or backflux. Choose half the l02_lonp2 exchange coefficient at "
        "1 U carrier to represent a slower ADP route. No measured ratio."
    )
    carrier: Stock = reads_amount(U)
    cyt_adp: Stock = reads_amount(U)
    local_adp: Stock = reads_amount(U)
    cyt_amp: Stock = reads_amount(U)
    local_amp: Stock = reads_amount(U)
    activity = parameter(0.1 / (U * U * T), nonnegative=True)
    exchange = cycle(
        rate=activity * carrier * cyt_adp * local_amp,
        per_cycle=[move(1, cyt_adp, local_adp), move(1, local_amp, cyt_amp)],
        publish_extent=True,
    )


carrier = cell.stock(peroxisome, "active_slc25a17", U)
local_amp = cell.stock(peroxisome, "amp", U)
transport = PeroxisomalCounterExchange(
    carrier=carrier, cyt_adp=adp_c, local_adp=local_adp, cyt_amp=amp, local_amp=local_amp,
)
supply = synthesis(carrier, 0.1 * U / T, source="Effective insertion balances retirement at 1 U.")
loss = degradation(carrier, 0.1 / T, source="Assume 10 T lifetime like the LONP2 scenario.")
parts: tuple[Component, ...] = (transport, supply, loss)
start: dict[Stock, Quantity] = {carrier: 1 * U, local_amp: 0 * U}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=carrier).named("bl_l11_pmp34_carrier_access"),
    SharedDemand(pool=local_amp).named("bl_l11_pmp34_local_amp_access"),
)
