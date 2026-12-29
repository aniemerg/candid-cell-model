"""Vary ADGRG6 with equal secreted collagen VI and resting Gi2.
Compare biglycan retention and RGS17 turnover. One occupied site
holds one receptor and four of each canonical VI chain. Each exchange
retains the receptor complex and displaces one GDP for one GTP.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_col6 import secreted
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_gpr171 import BigLenResponse, resting, active, gtp, gdp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class CollagenGi(BigLenResponse):
    source = (
        "Q86SQ4 PMID 37296671 collagen VI-biased Gi response through "
        "GPR126. Select mature receptor and accessible Gi2. In the "
        "ligand position use the same single accessible contact per "
        "secreted tetramer as biglycan. Assume exclusion during contact "
        "without claiming overlapping epitopes. Borrow 4 T residence "
        "from biglycan and 1 T unit exchange from GPR171. Other ligand "
        "contexts and Gs coupling outside this comparison."
    )


free = cell.stock(cytosol, "surface_adgrg6", U)
held = cell.stock(cytosol, "adgrg6_collagen_vi", U)
parts: tuple[Component, ...] = (
    CollagenGi(peptide=secreted, free=free, bound=held, ready=resting, active=active,
               gtp=gtp, gdp=gdp, release=0.25 / T),
    Access(pool=free).named("adgrg6_access"),
    synthesis(free, 0 * U / T, source="Optional mature receptor pulse."),
    degradation(free, 0.05 / T, source="Borrow M2 free lifetime of 20 T, protected in contact."),
)
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}
