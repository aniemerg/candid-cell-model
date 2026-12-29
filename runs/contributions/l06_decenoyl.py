"""Human-GEM 2.2.0 MAR04462 (CC BY 4.0). Select the 3Z isomer
from palmitoleate shortening (PMC11412349). Compare ECI1 entry
with carnitine recycling. One chain per ester, one free carnitine
returned per CACT import and one matrix CoA used by CPT2. Retain
2E and 4Z isomers in their own routes.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l03_palmitoleate import cis
from runs.contributions.l06_decanoyl import DecanoylExchange, carrier, carnitine, coa, cpt1, cpt2, cyt_coa, inner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell


class MonoeneExchange(DecanoylExchange):
    source = (
        "Select CPT1A, shared CACT and CPT2. Assume reversible "
        "3Z access at the same dilute 1/(U² T) scale as saturated "
        "C10 without assigning activity to CPT1C."
    )


chain = cell.stock(cytosol, "cis_3_decenoyl_coa", U)
outer = cell.stock(cytosol, "cis_3_decenoylcarnitine", U)
ester = cell.stock(matrix, "cis_3_decenoylcarnitine", U)
parts: tuple[Component, ...] = (
    MonoeneExchange(sites=cpt1, left=chain, cosubstrate=carnitine,
                     right=outer, coproduct=cyt_coa).named("cpt1_3z_decenoyl"),
    MonoeneExchange(sites=carrier, left=outer, cosubstrate=inner,
                     right=ester, coproduct=carnitine).named("cact_3z_decenoyl"),
    MonoeneExchange(sites=cpt2, left=ester, cosubstrate=coa,
                     right=cis, coproduct=inner).named("cpt2_3z_decenoyl"),
    Access(pool=outer).named("outer_3z_decenoylcarnitine_access"),
    Access(pool=ester).named("matrix_3z_decenoylcarnitine_access"),
    Access(pool=cis).named("matrix_3z_decenoyl_coa_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (chain, outer, ester)}
