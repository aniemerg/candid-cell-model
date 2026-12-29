"""With limiting POP4, vary RPP21 supply at equal incomplete P
and MRP RNA inputs. Follow tRNA leader removal versus MRP processing.
Each additional P assembly retains one RPP21 through subsequent steps.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l04_rpp40 import SubunitAccess
from runs.contributions.l05_rpp38 import Rpp38Recruitment
from runs.contributions.l06_pop4 import p
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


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
parts: tuple[Component, ...] = (
    assembly, SubunitAccess(free=free).named("rpp21_access"),
    synthesis(free, 0 * U / T, source="Optional nuclear RPP21 delivery."),
    degradation(free, 0.1 / T, source="Assume free lifetime of 10 T as for POP4."),
)
start: dict[Stock, Quantity] = {free: 0 * U, precursor: 0 * U}
