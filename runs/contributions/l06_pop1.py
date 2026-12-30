"""At fixed RPP38 and RPP40 supply vary POP1. Follow tRNA leader
removal versus MRP processing of post-A1 material. Each additional
nuclear assembly retains one functional POP1 allotment across later steps.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l04_rpp40 import SubunitAccess
from runs.contributions.l05_rpp38 import Rpp38Recruitment, p, mrp
from runs.nuclear_inventory import cell, nucleus
from runs import expression_sources
from runs.protein_turnover import degradation


class Pop1Recruitment(Rpp38Recruitment):
    source = (
        "Q99575, PMIDs 30454648 and 16723659. CPX-2877 counts one POP1 "
        "in human RNase P. CPX-2876 leaves MRP copy count unresolved. "
        "Use one functional POP1 equivalent per assembly for both. "
        "Assume preloaded complementary components, POP1 before RPP38, "
        "1 T capture at unit partners and stable incorporation as in "
        "l05_rpp38. No hours-to-T mapping for PMID 29449567."
    )


free = cell.stock(nucleus, "free_pop1", U)
p_core = cell.stock(nucleus, "rnase_p_before_pop1_rpp38_p3_rpp40", U)
mrp_core = cell.stock(nucleus, "mrp_before_pop1_rpp38_p3_rpp40", U)
# POP1 (UniProt Q99575, GO:0004526) supplies the nucleus pool read by Pop1Recruitment.
# Fold the cytosolic chain before nuclear entry. Deliver one subunit per chain and leave
# partner requirements to the existing reaction.
# The empty message cohort replaces the optional zero supply. The initial protein is
# unchanged.
expression_birth = expression_sources.supply(
    "POP1", free, 0 * U / T,
    source='Optional free nuclear POP1 input.',
    route="nuclear_folding", existing_message=True,
)
parts: tuple[Component, ...] = (
    Pop1Recruitment(protein=free, partners=p_core, loaded=p).named("pop1_p"),
    Pop1Recruitment(protein=free, partners=mrp_core, loaded=mrp).named("pop1_mrp"),
    SubunitAccess(free=free).named("pop1_access"),
    *expression_birth.parts,
    degradation(free, 0.1 / T, source="Borrow free RPP38 lifetime 10 T."),
)
start: dict[Stock, Quantity] = {free: 0 * U, p_core: 0 * U, mrp_core: 0 * U}
start.update(expression_birth.start)
