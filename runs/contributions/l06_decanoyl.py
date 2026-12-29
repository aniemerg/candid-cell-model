"""Human-GEM 2.2.0 MAR04457 (CC BY 4.0). Select CPT1A.
Compare MCAD entry against net C10 export from chain shortening.
One C10 per acyl-CoA or carnitine ester. A complete inward turn
exchanges one matrix CoA for one cytosolic CoA in the free pools,
with no net carnitine loss. No obligate shuttle for free decanoate.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l03_c10 import c10
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_oleoyl import ReversiblePair, carrier, carnitine, coa, cpt1, cpt2, cyt_coa, inner
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell


class DecanoylExchange(ReversiblePair):
    source = (
        "MAR04457 for reversible C10 transfer. Assume CACT and "
        "CPT2 accept the corresponding ester. Borrow shared C18:1 "
        "symmetric dilute exchange 1/(U² T) and equal effective "
        "volumes without inferring C10 preference or transport bias."
    )


chain = cell.stock(cytosol, "decanoyl_coa", U)
outer = cell.stock(cytosol, "decanoylcarnitine", U)
ester = cell.stock(matrix, "decanoylcarnitine", U)
parts: tuple[Component, ...] = (
    DecanoylExchange(sites=cpt1, left=chain, cosubstrate=carnitine,
                      right=outer, coproduct=cyt_coa).named("cpt1_decanoyl"),
    DecanoylExchange(sites=carrier, left=outer, cosubstrate=inner,
                      right=ester, coproduct=carnitine).named("cact_decanoyl"),
    DecanoylExchange(sites=cpt2, left=ester, cosubstrate=coa,
                      right=c10, coproduct=inner).named("cpt2_decanoyl"),
    Access(pool=outer).named("outer_decanoylcarnitine_access"),
    Access(pool=ester).named("matrix_decanoylcarnitine_access"),
    Access(pool=c10).named("matrix_decanoyl_coa_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (chain, outer, ester)}
