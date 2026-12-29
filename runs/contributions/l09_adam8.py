"""R-HSA-3788061. PMID 19714641 identifies the Ala271 cut
in fibronectin with ADAM8 from human chondrocytes. Transfer
susceptibility to exposed, mobile pericellular FN only. Compare
TGM2 ammonium release with equal initial FN and variable ADAM8.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_acan_mmp13 import AggrecanCollagenase
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_tgm2 import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class FibronectinLinkerCut(AggrecanCollagenase):
    source = (
        "Assume one accessible linker per mobile FN equivalent and "
        "one mature surface ADAM8 unit held until the first cut. "
        "Borrow MMP14 capture at 1/(U T) and cleavage 0.2/T. Follow "
        "the N-terminal piece and all remaining material separately. "
        "Exclude secondary cuts and fragment crosslinking."
    )


active = cell.stock(cytosol, "surface_mature_adam8", U)
held = cell.stock(cytosol, "surface_adam8_fn", U)
amino = cell.stock(cytosol, "pericellular_adam8_fn_amino", U)
remainder = cell.stock(cytosol, "pericellular_adam8_fn_remainder", U)
parts: tuple[Component, ...] = (
    FibronectinLinkerCut(enzyme=active, substrate=free, bound=held, residual=amino, released=remainder),
    Access(pool=active).named("surface_adam8_access"),
    synthesis(active, 0 * U / T, source="Optional processed surface enzyme pulse."),
    degradation(active, 0.05 / T, source="Borrow MMP14 free lifetime 20 T."),
)
# Add held and either fragment series to the original mobile FN balance.
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, held, amino, remainder)}
