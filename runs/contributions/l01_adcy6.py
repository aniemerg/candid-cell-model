"""Compare PDE4C recovery of AMP and bulk cAMP at fixed ADCY6 across
calcium pulses. One ATP becomes one cAMP and one PPi. Retain the
existing ciliary diffusion route and avoid adding a second bulk source.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l01_pde4c import local
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l10_exchange import atp_c
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CiliaryCyclase(Component):
    source = (
        "O43306 RHEA:15389. PMC3127890 renal epithelial ciliary PDE4C "
        "complex includes calcium-inhibitable AC5/6. Resolve ADCY6 as "
        "one possible isoform. Assume permissive Gs in active abundance, "
        "rapid ATP and PPi exchange, and bulk exchangeable calcium as a "
        "proxy for local exposure. Synthetic 1 U half-inhibition, borrow "
        "l06_adrb1 full activation rate in the dilute ATP limit."
    )
    enzyme: Stock = reads_amount(U)
    calcium: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    cyclic: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    inhibition = parameter(1 / U, nonnegative=True)
    produce = cycle(rate=activity * enzyme * atp / (1 + inhibition * calcium),
                    per_cycle=[move(1, atp, cyclic), form(1, ppi)], publish_extent=True)


active = cell.stock(cilium, "active_adcy6", U)
parts: tuple[Component, ...] = (
    CiliaryCyclase(enzyme=active, calcium=calcium, atp=atp_c, cyclic=local, ppi=ppi),
    synthesis(active, 0 * U / T, source="Optional renal ciliary delivery pulse."),
    degradation(active, 0.05 / T, source="Borrow PDE4C active lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
