"""R-HSA-8855825. PMID 19657146 identifies an interglobular
HTRA1 cut on human aggrecan. PMID 26385991 describes a trimer
with three nearby active sites. Assume one bulky aggregate per
trimer encounter. Compare HAPLN1 retention on intact versus
cut cores and availability to the tenascin bridge.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_acan import retained
from runs.contributions.l09_acan_mmp13 import AggrecanCollagenase
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class HtraAggrecanCut(AggrecanCollagenase):
    source = (
        "Assume active extracellular trimer and 1/(U T) capture, "
        "0.2/T processing as for MMP13. Hold ten HA repeats and "
        "one HAPLN1 through the bound intermediate and residual "
        "G1 product. Keep the released C-terminal fragment distinct."
    )


active = cell.stock(cytosol, "matrix_htra1_active_trimer", U)
held = cell.stock(cytosol, "matrix_htra1_held_acan", U)
residual = cell.stock(cytosol, "matrix_htra1_acan_g1_ha_hapln1", U)
released = cell.stock(cytosol, "matrix_htra1_acan_igd_c_fragment", U)
# Human hepatocyte totals (PMID 35579278) and half-lives (PMID 29449567)
# do not specify active cartilage trimers or their extracellular lifetime.
parts: tuple[Component, ...] = (
    HtraAggrecanCut(enzyme=active, substrate=retained, bound=held,
                    residual=residual, released=released),
    Access(pool=active).named("active_htra1_access"),
    synthesis(active, 0 * U / T, source="Optional secretion of active trimers."),
    degradation(active, 0.05 / T, source="Borrow MMP13 20 T lifetime for free trimers."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, held, residual, released)}
