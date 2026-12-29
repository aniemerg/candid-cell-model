"""Follow capped early-termination products through ZC3H4 disposal.

R-HSA-9935290 includes WDR82 in the degrading complex. Human nuclear
exosome-MTR4 structure (PMID 29906447) motivates one pooled nuclear
exosome with DIS3 and EXOSC10 activities in the existing RRP6 stock.
Treat full digestion as one lumped event. As in R-HSA-9934763 modeling,
assume release of one cap remnant for nuclear DcpS. Count body and cap
separately and retain both catalysts. No individual base yields assumed.

Supply naked capped transcripts here to compete for CBC and ARS2.
Compare 0.1 vs 1 U WDR82 with both short RNA inputs and follow residual
cap turnover. Count free, CBC-bound, CBCA, restricted, NEXT-bound and
docked plus cumulative digestion for one cohort. Cumulative digestions
across both routes equal waiting caps plus nuclear scavenging extent.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l04_zc3h4 as restrictor, l09_srrt as cap
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class RestrictorCapBinding(cap.CapResidence):
    source = (
        "PMID 37329883. Assume short terminated cargo assembles CBCA "
        "on the same 1 T timescale at unit inputs as the PROMPT route. "
        "Use shared CBC and SRRT ceilings from l04_cbca_prompt."
    )


short = cell.stock(nucleus, "capped_early_terminated_rna", U)
bound = cell.stock(nucleus, "cbc_early_terminated_rna", U)
capture = RestrictorCapBinding(cap=short, cbc=cap.free, bound=bound,
                               factor=cap.srrt, held=restrictor.cargo)
parts: tuple[Component, ...] = (
    capture,
    Access(pool=bound).named("cbc_early_termination_access"),
    Access(pool=restrictor.cargo).named("cbca_early_termination_access"),
)
start: dict[Stock, Quantity] = {short: 0 * U, bound: 0 * U}
