"""Optional motile cilium. Use free FBXL13 instead of a separate
DRC6 pulse. Compare CEP192 tagging and DRC5 scaffold occupancy at
fixed launch capacity. Each train and new DRC6-bearing assembly
retains one FBXL13 that cannot assemble into SCF.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_drc5 import six
from runs.contributions.l09_fbxl13 import adaptor
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_drc1 import NexinEntry, cilium, motor, slots, atp_c, adp_c, phosphate_c
from runs.nuclear_inventory import cell


class DrcSixEntry(NexinEntry):
    source = (
        "Reactome 99 R-HSA-9993560 and Pharos FBXL13 identify DRC6. "
        "Assume a common uncommitted cytosolic pool before SCF capture "
        "and import, with individual IFT delivery as a limiting case. "
        "Borrow DRC1:2 one slot, one KIF3, 1 T unit-input loading and "
        "transit and one effective ATP per trip. l01_drc5 owns docking."
    )


loaded = cell.stock(cilium, "fbxl13_on_ift", U)
parts: tuple[Component, ...] = (
    Access(pool=adaptor).named("free_fbxl13_access"),
    DrcSixEntry(cargo=adaptor, kinesin=motor, slot=slots, loaded=loaded,
                delivered=six, atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {loaded: 0 * U}
