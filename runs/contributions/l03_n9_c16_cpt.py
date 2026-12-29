"""Human-GEM MAR02635. Select matrix CPT2. Preserve geometry
during acyl transfer and SLC25A20 exchange (PMC8066319).
Borrow C12 dilute rates for reversible passage. No substrate
preference inferred. Select the 7Z oleate shortening product,
separate from CPT2 exchange of 9Z palmitoleoyl-CoA.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l03_bbox1 import carrier, carnitine, inner, cpt2, coa
from runs.contributions.l03_oleate import c16
from runs.contributions.l08_cact_c12 import AcylPassage
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell


ester_c = cell.stock(cytosol, "cis_7_hexadecenoylcarnitine", U)
ester_m = cell.stock(matrix, "cis_7_hexadecenoylcarnitine", U)
parts: tuple[Component, ...] = (
    AcylPassage(channel=carrier, enzyme=cpt2, outer=carnitine, inner=inner,
                ec=ester_c, em=ester_m, free=coa, acyl=c16).named("n9_c16_cpt_passage"),
    Access(pool=ester_m).named("matrix_cis_7_hexadecenoylcarnitine_access"),
    Access(pool=c16).named("n9_c16_cpt_thioester_access"),
)
# Reverse passage frees one matrix CoA and transfers one acyl
# chain outward while preserving total free plus bound carnitine.
start: dict[Stock, Quantity] = {ester_c: 0 * U, ester_m: 0 * U}
