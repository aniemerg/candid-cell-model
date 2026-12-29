"""Q8N344, PMID 28046085. Human MIER2 complexes recruit
HDAC1 and exhibit deacetylase activity. Select HDAC1 only,
as reported for HeLa. Use H3K27ac as a representative assay
substrate for the shared cell. Site preference is unknown.
Compare BRD4 access and HDAC1 remaining for SKOR2-dependent
ID1 repression at equal active HDAC1 across MIER2 pulses.
The latter is a conditional competition effect, with no direct
MIER2 target promoter inferred. Retain one HDAC1 per assembly.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l07_cbx4_sumo import HDACCapture, hdac
from runs.nuclear_inventory import acetylated, cell, nucleus, unmarked


class MierErasure(Component):
    source = "Borrow NuRD 0.4/(U T) for an HDAC1-containing complex. Water buffered."
    active: Stock = reads_amount(U)
    before: Stock = reads_amount(U)
    after: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    activity = parameter(0.4 / (U * T), nonnegative=True)
    remove = cycle(rate=activity * active * before,
                   per_cycle=[move(1, before, after), form(1, released)], publish_extent=True)


acetate = cell.stock(nucleus, "mier2_released_acetate", U)
free = cell.stock(nucleus, "available_mier2", U)
active = cell.stock(nucleus, "mier2_hdac1", U)
parts: tuple[Component, ...] = (
    # Borrow DNMT3A contact timing, 1 T unit capture and 2 T residence.
    HDACCapture(scaffold=free, partner=hdac, assembled=active).named("mier2_capture"),
    MierErasure(active=active, before=acetylated, after=unmarked, released=acetate),
)
start: dict[Stock, Quantity] = {acetate: 0 * U, free: 0 * U, active: 0 * U}
