"""R-HSA-9969871. Resolve the RPAP3 tether, not a completed dynein arm.

PMID 29662061, human R2TP cryo-EM and biochemistry support RPAP3
coupling a single RUVBL ring to HSP90. Use one available dimer per
ring as a coarse occupancy assumption. Select empty dimers to avoid
assuming simultaneous binding to FKBP8-occupied sites. During an
optional motile-cilia pulse this reduces available dimers for FKBP8
loading and rings for separation. Each tether retains two HSP90AA1
and one RPAP3:PIH1D1 pair. PAQosome sets remain separate.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter,
    proportional, reads_amount, share, spend,
)
from runs.contributions.l12_fkbp8 import empty
from runs.contributions.l12_ruvbl import complexed
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Rpap3Tether(Component):
    source = (
        "Borrow per-site FKBP8 encounter scale at 1 U dimer and R2TP "
        "2 T residence. Allow two ring mobilizations per T. No ATP "
        "turnover attributed to the tether alone."
    )
    ring: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    rings = share(ring, capacity=limit * ring, grant=proportional)
    associate = cycle(
        rate=capture * ring * dimer,
        per_cycle=[move(1, ring, occupied), spend(1, dimer)],
        publish_extent=True,
    )
    separate = cycle(
        rate=release * occupied,
        per_cycle=[move(1, occupied, ring), form(1, dimer)],
        publish_extent=True,
    )


tether = cell.stock(cytosol, "r2tp_hsp90aa1_dimer", U)
parts: tuple[Component, ...] = (Rpap3Tether(ring=complexed, dimer=empty, occupied=tether),)
start: dict[Stock, Quantity] = {tether: 0 * U}
