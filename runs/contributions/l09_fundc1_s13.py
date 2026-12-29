"""R-HSA-8948039, Chen et al. PMID 24746696. Cytosolic CK2
marks Ser13 on the exposed FUNDC1 tail. Compare the Ser17 route
at matched receptor input. Restrict to the enhanced LC3 branch,
assuming inhibitory Ser13 precludes the permissive encounter.
No claim that the two modifications are chemically exclusive.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l06_cdh1_ck2 import CadherinTailTransfer, active
from runs.contributions.l03_mito_ulk1 import fundc1
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Fundc1Inhibition(CadherinTailTransfer):
    source = (
        "Assume access to the same cytosolic CK2 as the cadherin "
        "tail. Borrow 1/T at unit CK2 and saturating ATP with 1 U "
        "midpoint. Move one phosphate per diverted receptor patch."
    )


ps13 = cell.stock(cytosol, "mito_fundc1_ps13", U)
parts: tuple[Component, ...] = (
    Fundc1Inhibition(kinase=active, before=fundc1, after=ps13, atp=atp_c, adp=adp_c),
    Access(pool=fundc1).named("fundc1_unmarked_access"),
)
# Include ps13 in the patch balance before ULK1 recruitment.
start: dict[Stock, Quantity] = {ps13: 0 * U}
