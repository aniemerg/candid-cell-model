"""UBA3-NAE1 thioester loading from recycled mature NEDD8.

Q8TBC4 PMID 9694792. One ATP becomes AMP and PPi per modifier.
Treat total active E1 as including occupied sites. The initial 1 U
is fully loaded in l09_ube2m. Both E2 transfers spend donor and thus
expose an empty site without requiring independent E1 return fluxes.
Use initial total >= loaded and balanced replacement during the pulse.
Treat rapidly replaced sites as retaining occupancy. Ignore second
adenylate binding. Count free plus E1-bound modifier and downstream
conjugates including losses for the NEDD8 balance.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from runs.contributions.l05_dtd1 import amp, ppi
from runs.contributions.l08_glut1 import downhill
from runs.contributions.l09_senp8 import mature
from runs.contributions.l09_ube2m import donor
from runs.contributions.l10_exchange import atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Nedd8Activation(Component):
    source = (
        "Assume half saturation at 1 U each of ATP and NEDD8 and "
        "maximum 1/T per unoccupied site, matching the E2 transfer "
        "timescale. Ignore back reaction with PPi."
    )
    total: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    activate = cycle(
        rate=turnover * downhill.of(total, loaded) * free / (1 * U + free) * atp / (1 * U + atp),
        per_cycle=[spend(1, atp), spend(1, free), form(1, loaded), form(1, amp), form(1, ppi)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_nae1_uba3_total", U)
reaction = Nedd8Activation(total=active, loaded=donor, free=mature, atp=atp_c, amp=amp, ppi=ppi)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0.1 * U / T, source="Assume balanced maturation at 1 U active enzyme."),
    degradation(active, 0.1 / T, source="Illustrative mean active lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, }
