"""Q8IYU8, R-HSA-8953461, PMC4307384. Select the IMS
MICU1:MICU2 pair. MICU2 supplies a sensor subunit, not a
calcium permeation pathway. l02_micu1 resolves mixed disulfide
formation before recruitment to MCU:EMRE. l03_uniporter handles
the cooperative response and charges the electrical gradient.
Use a non-neuronal pulse without MICU3.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions import translation as tr
from runs.contributions.l02_micu1 import second
from runs.contributions.l03_tom_transit import TomTransit, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SensorImport(TomTransit):
    source = (
        "Assume a single TOM passage per chain as for ATP5F1B, "
        "with subsequent sorting and processing rapid relative "
        "to CHCHD4-assisted pairing. No matrix delivery of mature "
        "MICU2. Assume stable translated chains over the pulse."
    )


message = cell.stock(cytosol, "micu2_mrna", U)
engaged = cell.stock(cytosol, "micu2_ribosomes", U)
precursor = cell.stock(cytosol, "precursor_micu2", U)
bound = cell.stock(cytosol, "tom_engaged_micu2", U)
parts: tuple[Component, ...] = (
    tr.Translation(message=message, free=tr.free, engaged=engaged,
                   product=precursor).named("translate_micu2"),
    SensorImport(pore=free, cargo=precursor, engaged=bound, delivered=second),
)
# Vary message at matched MICU1, waiting pores and calcium.
# Count one translated chain in each new regulated channel,
# alongside precursor, TOM cargo, free MICU2 and sensor pairs.
# Each subsequent inward Ca uses two drive units shared with ATP
# synthesis and can affect PDP1. The 12200 total copies per
# hepatocyte (PMID 35579278 row 7156) do not fix free sensor.
start: dict[Stock, Quantity] = {s: 0 * U for s in (message, engaged, precursor, bound)}
