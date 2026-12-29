"""O75339 PMID 15864306 supports direct TGF-beta1 binding by CILP.
Use an optional disc matrix pulse. Follow mature ligand after MMP
cleavage of decorin. Free ligand can return to intact decorin or
bind CILP. No assigned CILP pyrophosphatase or receptor activity.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_bgn import ProteoglycanRetention
from runs.contributions.l09_dcn_mmp7 import ligand, dcn, complexed
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DiscRetention(ProteoglycanRetention):
    source = (
        "Assume one mature dimer per available binding unit. Borrow "
        "l02_slrp_tgfb 1/(U T) capture and 1/T release for both partners "
        "to isolate availability. CILP affinity remains uncalibrated."
    )


cilp = cell.stock(cytosol, "matrix_cilp1", U)
held = cell.stock(cytosol, "matrix_tgfb1_cilp1", U)
parts: tuple[Component, ...] = (
    Access(pool=ligand).named("matrix_tgfb1_access"),
    DiscRetention(core=cilp, partner=ligand, bound=held, off=1 / T).named("cilp1_tgfb1"),
    DiscRetention(core=dcn, partner=ligand, bound=complexed, off=1 / T).named("dcn_tgfb1"),
)
# At equal protease and decorin input vary CILP. Compare decorin
# occupancy on collagen VI. Free, DCN-bound and CILP-bound ligand sum
# is conserved even during DCN proteolysis.
start: dict[Stock, Quantity] = {cilp: 0 * U, held: 0 * U}
