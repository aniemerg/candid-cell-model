"""PMC9066061. ENKD1 promotes CP110 removal from the mother
centriole by competing with CEP97. Resolve displacement on the
processed cap separately from free CP110 competition. Vary ENKD1
with no initial soluble CP110 and compare NPHP5 gate opening.
One event releases one CEP290 site, one CEP97, one bisphosphorylated
MPP9 fragment set and one ENKD1:CP110 pair. Its existing off-rate
returns free CP110 and ENKD1.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_nphp5 import sites
from runs.contributions.l12_cp110 import marked, fragments, cep97
from runs.contributions.l12_enkd1 import free, held


class DistalCapExchange(Component):
    source = (
        "Assume transient exposure of the CP110 contact after MPP9 "
        "processing, followed by ENKD1 trapping and rapid release "
        "of residual CEP97. Use the soluble encounter scale of "
        "1/(U T). Processing order and effective rate are assumed. "
        "Leave MPP9 clearance and sharing of processed caps intact."
    )
    competitor: Stock = reads_amount(U)
    cap: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    complex_pool: Stock = reads_amount(U)
    gate: Stock = reads_amount(U)
    remnant: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    uncap = cycle(rate=capture * competitor * cap,
                  per_cycle=[move(1, competitor, complex_pool), move(1, cap, gate),
                             form(1, displaced), form(1, remnant)], publish_extent=True)


parts: tuple[Component, ...] = (
    DistalCapExchange(competitor=free, cap=marked, displaced=cep97,
                      complex_pool=held, gate=sites, remnant=fragments),
    Access(pool=free).named("enkd1_access"),
)
start: dict[Stock, Quantity] = {}
