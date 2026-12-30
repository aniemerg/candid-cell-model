"""With limiting POP4, vary RPP21 supply at equal incomplete P
and MRP RNA inputs. Follow tRNA leader removal versus MRP processing.
Each additional P assembly retains one RPP21 through subsequent steps.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l04_rpp40 import SubunitAccess
from runs.contributions.l05_rpp38 import Rpp38Recruitment
from runs.contributions.l06_pop4 import p
from runs.nuclear_inventory import cell, nucleus
from runs import expression_sources
from runs.protein_turnover import degradation


class Rpp21Capture(Rpp38Recruitment):
    source = (
        "Q9H633, PMID 30454648, CPX-2877 one RPP21 per RNase P. "
        "CPX-2876 lacks RPP21, so MRP competes for POP4 without "
        "consuming RPP21. Assume H1 RNA with complementary partners "
        "accepts RPP21 before POP4 for this cohort. Borrow RPP38 "
        "1 T capture at unit inputs, stable over a short pulse."
    )


free = cell.stock(nucleus, "free_rpp21", U)
precursor = cell.stock(nucleus, "rnase_p_before_rpp21_pop4_pop1_rpp38_p3_rpp40", U)
assembly = Rpp21Capture(protein=free, partners=precursor, loaded=p)
# RPP21 (UniProt Q9H633, GO:0004526) supplies the nucleus pool read by Rpp21Capture.
# Combine folding and nuclear delivery into one effective transit. Deliver one subunit per
# chain and leave partner requirements to the existing reaction.
# The empty message cohort replaces the optional zero supply. The initial protein is
# unchanged.
expression_birth = expression_sources.supply(
    "RPP21", free, 0 * U / T,
    source='Optional nuclear RPP21 delivery.',
    route="nuclear", existing_message=True,
)
parts: tuple[Component, ...] = (
    assembly, SubunitAccess(free=free).named("rpp21_access"),
    *expression_birth.parts,
    degradation(free, 0.1 / T, source="Assume free lifetime of 10 T as for POP4."),
)
start: dict[Stock, Quantity] = {free: 0 * U, precursor: 0 * U}
start.update(expression_birth.start)
