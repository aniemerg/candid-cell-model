"""Human-GEM MAR03116. l03_stearoyl already hydrates the VLCAD
product. Supply the missing C18:0 precursor through reversible
carnitine exchange (PMC8066319). Assume access from the common
cytosolic TECR product, with no ER or mitochondrial channeling.
Borrow dilute C18:1 transport rates and shared active enzyme pools.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l03_stearoyl import c18
from runs.contributions.l06_scd5 import stearoyl
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_oleoyl import ReversiblePair, carrier, carnitine, coa, cpt1, cpt2, cyt_coa, inner
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell


outer = cell.stock(cytosol, "stearoylcarnitine", U)
ester = cell.stock(matrix, "stearoylcarnitine", U)
parts: tuple[Component, ...] = (
    ReversiblePair(sites=cpt1, left=stearoyl, cosubstrate=carnitine,
                   right=outer, coproduct=cyt_coa).named("cpt1_stearoyl"),
    ReversiblePair(sites=carrier, left=outer, cosubstrate=inner,
                   right=ester, coproduct=carnitine).named("cact_stearoyl"),
    ReversiblePair(sites=cpt2, left=ester, cosubstrate=coa,
                   right=c18, coproduct=inner).named("cpt2_stearoyl"),
    Access(pool=outer).named("outer_stearoylcarnitine_access"),
    Access(pool=ester).named("matrix_stearoylcarnitine_access"),
    Access(pool=c18).named("matrix_stearoyl_coa_access"),
)
# At equal TECR flux vary carnitine. Net import consumes one matrix
# CoA, releases one cytosolic CoA and diverts one C18 from SCD5.
start: dict[Stock, Quantity] = {outer: 0 * U, ester: 0 * U}
