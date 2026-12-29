"""Compare GRASP65 bridge retention and centrosomal CEP215 marking
with and without primed Golgi matrix. Include docked in PLK1 and
matrix totals, with one Rab1A-GTP and all five CDK1 marks retained.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_gravin import free
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l11_mitotic_gm130 import product
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MatrixRecruitment(SkaPairing):
    source = (
        "R-HSA-2172194 PMID 15678101 mitotic Golgi recruitment. "
        "One active T210-PLK1 per CDK1-modified GRASP65:GM130:Rab1 "
        "assembly. Treat phosphorylated GRASP65 and Rab1 docking "
        "as alternatives on one assembly. GM130 alone is insufficient. "
        "Borrow gravin encounter 1/(U T) and escape 0.5/T. Bound "
        "kinase excluded from soluble clients over this contact."
    )


docked = cell.stock(cytosol, "five_marks_gorasp1_golga2_rab1a_gtp_plk1", U)
parts: tuple[Component, ...] = (MatrixRecruitment(first=product, second=free, pair=docked).named("golgi_plk1_matrixrecruitment"),)
start: dict[Stock, Quantity] = {docked: 0 * U}
