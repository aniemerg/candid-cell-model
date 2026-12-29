"""R-HSA-9838081. Restrict the ATP5F1B candidate to the same
unprotected matrix pool accessible to CLPXP (R-HSA-9838289).
Recruitment by ATPAF1 shields beta from either protease. Assume
equal capture propensities at unit free machinery pending evidence
of relative client selection. These are alternative exits of one
pulse, with no additional constitutive loss of ATP synthase.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l03_atp5f1b import beta
from runs.contributions.l03_lonp1 import LonCapture, lon, atp_m, adp_m, phosphate
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


held = cell.stock(matrix, "lonp1_bound_atp5f1b", U)
retired = cell.stock(matrix, "lonp1_digested_atp5f1b_equivalents", U)
# l03_clpxp_beta owns free beta allocation. Include both occupied
# pools and both retired tallies against MPP leader production.
# On release one free LONP1 is available again to P5CS.
parts: tuple[Component, ...] = (
    LonCapture(protease=lon, client=beta, held=held, retired=retired,
               atp=atp_m, adp=adp_m, pi=phosphate).named("lon_atp5f1b"),
    Access(pool=held).named("lon_beta_access"),
)
start: dict[Stock, Quantity] = {held: 0 * U, retired: 0 * U}
