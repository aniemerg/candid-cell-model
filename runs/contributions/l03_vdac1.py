"""P21796 RHEA:29823 PMID 8420959. Track chloride current through
open VDAC1 at negligible outer membrane voltage. Effective open
amount absorbs gating. Other ions buffer charge. No inner membrane
permeation. Bulk chloride also supplies the lysosomal transporter.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l06_slc6a14 import chloride_in
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class OuterPore(Component):
    source = (
        "Borrow 0.1 accessible volume ratio and nominal 2/T exit "
        "at 1 U open pore from l10_ckmt1 as a mixing scale. No "
        "single-channel conductance to amount conversion."
    )
    channel: Stock = reads_amount(U)
    bulk: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    fraction = parameter(0.1, nonnegative=True)
    conductance = parameter(2 / (U * T), nonnegative=True)
    enter = flow(source=bulk, target=local,
                 rate=conductance * channel * fraction * bulk, publish_total=True)
    leave = flow(source=local, target=bulk,
                 rate=conductance * channel * local, publish_total=True)


channel = cell.stock(cytosol, "open_outer_membrane_vdac1", U)
local = cell.stock(cytosol, "mitochondrial_inter_membrane_chloride", U)
parts: tuple[Component, ...] = (
    OuterPore(channel=channel, bulk=chloride_in, local=local),
    synthesis(channel, 0.05 * U / T, source="Assume maintenance at 1 U available pore."),
    degradation(channel, 0.05 / T, source="Borrow SLC25A51 model lifetime of 20 T."),
)
# Initially empty tracer space. At equal external uptake, compare cytosolic
# redistribution. Net pore entry equals gain in intermembrane chloride.
start: dict[Stock, Quantity] = {channel: 1 * U, local: 0 * U}
