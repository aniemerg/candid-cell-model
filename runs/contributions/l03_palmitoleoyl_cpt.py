"""MAR02640. Select cis-9 C16:1, distinct from oleate-derived
cis-7 C16:1. Apply PMC8066319 carnitine shuttle scheme as for C18:1
in l10_oleoyl. Borrow equal low-load coefficients and existing
carrier and enzyme turnover. CPT2 hepatocyte half-lives 109.022
and 109.963 h (PMID 29449567 row 1021) describe whole protein,
not the fraction available for C16:1 transfer.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l03_palmitoleate import c16
from runs.contributions.l03_porcn import donor
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_oleoyl import ReversiblePair, carrier, carnitine, coa, cpt1, cpt2, cyt_coa, inner
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell


outer = cell.stock(cytosol, "palmitoleoylcarnitine", U)
ester = cell.stock(matrix, "palmitoleoylcarnitine", U)
parts: tuple[Component, ...] = (
    ReversiblePair(sites=cpt1, left=donor, cosubstrate=carnitine,
                   right=outer, coproduct=cyt_coa).named("cpt1_palmitoleoyl"),
    ReversiblePair(sites=carrier, left=outer, cosubstrate=inner,
                   right=ester, coproduct=carnitine).named("cact_palmitoleoyl"),
    ReversiblePair(sites=cpt2, left=ester, cosubstrate=coa,
                   right=c16, coproduct=inner).named("cpt2_palmitoleoyl"),
    Access(pool=outer).named("outer_palmitoleoylcarnitine_access"),
    Access(pool=ester).named("matrix_palmitoleoylcarnitine_access"),
    Access(pool=c16).named("matrix_palmitoleoyl_coa_access"),
)
# At equal donor input vary matrix CoA. Complete import releases one
# cytosolic CoA and binds one matrix CoA while returning carnitine.
# PORCN loses the C16:1 donor as VLCAD gains access to it.
start: dict[Stock, Quantity] = {outer: 0 * U, ester: 0 * U}
