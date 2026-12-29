"""P10398, PMID 8621729. Activated ARAF from stimulated human cells
phosphorylated MEK1 preferentially over MEK2. Use only the MEK1
branch. Supply preactivated cytosol-accessible ARAF, including partner
requirements in its abundance. Resolve the two activation-loop serines
as first and second marks, without assigning site order. Assume release
between encounters and no appreciable ERK activation by single-mark MEK1.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_dusp7 import mek1
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l12_pak5 import substrate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ArafTransfer(Component):
    source = (
        "Assume 1 U common saturation for unmarked and primed MEK1, "
        "and 1/T maximum per site at unit ATP on the RAF1 timescale. "
        "Count one ATP per mark. Include singly marked MEK1 in the "
        "balance alongside KSR1-bound and free species. Buffer protons."
    )
    kinase: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    dual: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    _rate = activity * kinase * atp / (1 * U + free + single)
    prime = cycle(rate=_rate * free,
                  per_cycle=[move(1, free, single), move(1, atp, adp)], publish_extent=True)
    finish = cycle(rate=_rate * single,
                   per_cycle=[move(1, single, dual), move(1, atp, adp)], publish_extent=True)


active = cell.stock(cytosol, "active_araf", U)
single = cell.stock(cytosol, "single_activation_loop_phosphate_mek1", U)
parts: tuple[Component, ...] = (
    ArafTransfer(kinase=active, free=substrate, single=single, dual=mek1, atp=atp_c, adp=adp_c),
    # Singly marked MEK1 is now also taken by the endosomal MP1-p14 scaffold
    # in l11_mp1_mek1. One policy for the two routes, owned here.
    Access(pool=single).named("primed_mek1_access"),
    synthesis(active, 0 * U / T, source="Optional active ARAF pulse."),
    degradation(active, 0.5 / T, source="Assume transient 2 T mean active lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U, single: 0 * U}
