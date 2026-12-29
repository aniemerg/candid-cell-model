"""R-HSA-1592247. Keep the NRF1-responsive ATP5F1B transcript
in l03_atp5b_promoter. Route the translated cargo to R-HSA-1299476
via TOM (R-HSA-1268022) and TIM23-PAM (R-HSA-1299475). Use a
sequential handoff approximation for potentially coupled pores.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l03_p5cs as pam
from runs.contributions.l03_mpp_beta import incoming
from runs.contributions.l03_tom_transit import TomTransit, free
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell


class BetaMotor(pam.MatrixMotor):
    source = (
        "Borrow P5CS motor time and one ATP lower bound. Release "
        "ADP and precursor before resolving MPP cleavage separately."
    )


presented = cell.stock(cytosol, "tom_receptive_atp5f1b", U)
outer = cell.stock(cytosol, "tom_engaged_atp5f1b", U)
ims = cell.stock(matrix, "ims_pre_atp5f1b", U)
inner = cell.stock(matrix, "timm23_pam_atp5f1b", U)
bound = cell.stock(matrix, "hspa9_adp_atp5f1b", U)
parts: tuple[Component, ...] = (
    TomTransit(pore=free, cargo=presented, engaged=outer, delivered=ims).named("beta_tom_transit"),
    pam.PamEntry(precursor=ims, free=pam.slots, held=inner).named("beta_pam_entry"),
    Access(pool=pam.slots).named("pam_slot_access"),
    BetaMotor(held=inner, free=pam.slots, motor=pam.motor, complexed=bound,
              imported=incoming, atp=pam.atp_m, adp=pam.adp_m, pi=pam.phosphate),
)
# A bound motor excludes ALDH18A1 and holds one ADP. Each released
# beta enters the presequence pool exactly once before ATPAF1 access.
start: dict[Stock, Quantity] = {s: 0 * U for s in (presented, outer, ims, inner, bound)}
