"""Human-GEM MAR02618. Select matrix CPT2. Preserve geometry
during acyl transfer and SLC25A20 exchange (PMC8066319).
Borrow C12 dilute rates for reversible passage. No substrate
preference inferred. CPT2 intercepts C14 from palmitoleate
before VLCAD can supply cis-5 C12.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l03_bbox1 import carrier, carnitine, inner, cpt2, coa
from runs.contributions.l03_palmitoleate import c14
from runs.contributions.l08_cact_c12 import AcylPassage
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell


ester_c = cell.stock(cytosol, "cis_7_tetradecenoylcarnitine", U)
ester_m = cell.stock(matrix, "cis_7_tetradecenoylcarnitine", U)
parts: tuple[Component, ...] = (
    AcylPassage(channel=carrier, enzyme=cpt2, outer=carnitine, inner=inner,
                ec=ester_c, em=ester_m, free=coa, acyl=c14).named("n7_c14_cpt_passage"),
    Access(pool=ester_m).named("matrix_cis_7_tetradecenoylcarnitine_access"),
    Access(pool=c14).named("n7_c14_cpt_thioester_access"),
)
# Reverse passage frees one matrix CoA and transfers one acyl
# chain outward while preserving total free plus bound carnitine.
start: dict[Stock, Quantity] = {ester_c: 0 * U, ester_m: 0 * U}
