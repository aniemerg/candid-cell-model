"""Q96DA6, Cell Metab S155041311400182X. Mammalian PHB/DNAJC19
association motivates a second inner membrane destination for the
same inserted DNAJC19 used by MAGMAS. Assume distinct occupancies
before incorporation into TIM23. Compare import of P5CS across
PHB site pulses with identical MAGMAS, TIMM44 and TIMM23. Count
one DNAJC19 in each bound state, including assembled PAM units.
Do not infer a specific lipid reaction from altered acyl composition.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_timm44 import pam18, PamPair
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ProhibitinRecruitment(PamPair):
    source = (
        "One effective binding position in an assembled PHB1/PHB2 "
        "scaffold. Borrow MAGMAS 1/(U T) capture and 2 T residence "
        "without inferring oligomer size or measured preference."
    )


sites = cell.stock(matrix, "phb1_phb2_dnajc19_sites", U)
held = cell.stock(matrix, "phb_dnajc19", U)
# PMID 29449567 Data 2 row 1279 primary hepatocytes. Use mean
# total half-life as a provisional free-subunit proxy on the
# l02_timm44 10 min/T scale. Complexed chains protected.
loss = 0.693147 / (0.5 * (128.167 + 95.88) * 6 * T)
parts: tuple[Component, ...] = (
    ProhibitinRecruitment(core=sites, partner=pam18, bound=held, off=0.5 / T),
    Access(pool=pam18).named("dnajc19_partition"),
    synthesis(pam18, 0 * U / T, source="Conditional delivery of inserted DNAJC19."),
    degradation(pam18, loss, source="Human hepatocyte proxy including assembled forms."),
)
start: dict[Stock, Quantity] = {sites: 0 * U, held: 0 * U}
