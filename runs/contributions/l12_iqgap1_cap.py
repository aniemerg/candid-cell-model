"""R-HSA-5626507. PMID 21730051 reports inhibition of human
IQGAP1 barbed-end capping by calmodulin even without calcium.
Select free repaired CaM and one functional inhibitory occupancy.
In vitro 4 nM affinity for ADP ends and 40 nM for CaM cannot
calibrate the effective end-density and amount scales here.

Compare elongation and CLIP170 tethering at matched IQGAP1 with
different accessible CaM supply. Both new states each retain one
IQGAP1 unit. Cap counts one terminal ACTB and one end. Blocked
holds one CaM. Assume spatial separation from tip-bound scaffold.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_capza1 import CapZProtection
from runs.contributions.l02_msra import repaired
from runs.contributions.l05_iqgap1 import free
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l12_capg import vacant, filament
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class IqInhibition(BAF45Binding):
    source = "Assume 1/(U T) capture, 2 T residence and complete inhibition while bound."


class IqCap(CapZProtection):
    source = (
        "Use a permissive terminal nucleotide state. Borrow CapZ "
        "effective 1/(U² T) capture and 0.25/T off. Ignore bundling."
    )


cap = cell.stock(cytosol, "iqgap1_terminal_actb", U)
blocked = cell.stock(cytosol, "iqgap1_apo_cam", U)
parts: tuple[Component, ...] = (
    IqInhibition(scaffold=free, partner=repaired, assembled=blocked),
    IqCap(complexed=free, end=vacant, actin=filament, protected=cap),
)
start: dict[Stock, Quantity] = {cap: 0 * U, blocked: 0 * U}
