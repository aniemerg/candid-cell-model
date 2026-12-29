"""Human-GEM 2.2.0 MAR04475 (CC BY 4.0). Track the 2E,4Z form.
Vary carnitine supply and compare DECR1 NADPH demand for the
linoleate route. Count one diene per ester and one carnitine per
outer or inner conjugate. No merging with 2E,4E.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l03_decr1 import diene
from runs.contributions.l06_decanoyl import DecanoylExchange, carrier, carnitine, coa, cpt1, cpt2, cyt_coa, inner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell


class DieneExchange(DecanoylExchange):
    source = (
        "Select CPT1A and retain reversible 2E,4Z exchange with "
        "matrix CPT2 and CACT at the same illustrative low-load "
        "scale of 1/(U² T) as the C10 saturated substrate. "
        "Substrate-specific transport rates unresolved."
    )


chain = cell.stock(cytosol, "trans_2_cis_4_c10_coa", U)
outer = cell.stock(cytosol, "trans_2_cis_4_decadienoylcarnitine", U)
ester = cell.stock(matrix, "trans_2_cis_4_decadienoylcarnitine", U)
parts: tuple[Component, ...] = (
    DieneExchange(sites=cpt1, left=chain, cosubstrate=carnitine,
                  right=outer, coproduct=cyt_coa).named("cpt1_2e4z_decadienoyl"),
    DieneExchange(sites=carrier, left=outer, cosubstrate=inner,
                  right=ester, coproduct=carnitine).named("cact_2e4z_decadienoyl"),
    DieneExchange(sites=cpt2, left=ester, cosubstrate=coa,
                  right=diene, coproduct=inner).named("cpt2_2e4z_decadienoyl"),
    Access(pool=outer).named("outer_2e4z_decadienoylcarnitine_access"),
    Access(pool=ester).named("matrix_2e4z_decadienoylcarnitine_access"),
    Access(pool=diene).named("matrix_2e4z_decadienoyl_coa_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (chain, outer, ester)}
