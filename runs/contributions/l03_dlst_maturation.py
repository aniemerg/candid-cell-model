"""Human-GEM MAR04599. Use oxidized lipoyl DLST as the E1a
acceptor already tracked by l03_dhtkd1. Human LIPT1 transfer
from GCSH to E2 (PMID 29987032) motivates a separate apo cohort
for this complex. No transfer of free lipoamide. Distinguish
these units from the OGDH-associated arms in l10_dlst.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l03_dhtkd1 import oxidized
from runs.contributions.l03_lipt1 import LipoylTransfer, active, apo, oxidized as donor
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DLSTLoading(LipoylTransfer):
    source = (
        "Assume the same accessibility as vacant DLAT for newly "
        "delivered DLST. Count one functional lipoyl domain per unit."
    )


vacant = cell.stock(matrix, "oadh_apo_dlst", U)
parts: tuple[Component, ...] = (
    DLSTLoading(enzyme=active, donor=donor, unloaded=apo, vacant=vacant,
                competent=oxidized),
    Access(pool=vacant).named("oadh_apo_dlst_access"),
    Access(pool=oxidized).named("oadh_lipoyl_dlst_access"),
    synthesis(vacant, 0.05 * U / T, source="Assume one new domain per E1a delivery."),
    degradation(vacant, 0.05 / T, source="Borrow 20 T DHTKD1 lifetime for apo arms."),
    degradation(oxidized, 0.05 / T, source="Apply the same loss only to idle lipoylated arms."),
)
# At equal oxoadipate vary lipoyl-GCSH supply. Each loading adds one
# arm to oxidized + glutarylated + dithiol, at the expense of one
# glycine cleavage donor and one vacant DLST. Protect engaged arms.
start: dict[Stock, Quantity] = {vacant: 0 * U}
