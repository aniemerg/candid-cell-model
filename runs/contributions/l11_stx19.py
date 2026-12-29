"""At matched palmitoyl-CoA and ZDHHC7 vary STX19 message.
Compare GLUT4 storage entry. Count one chain per completed product
or loss and one acyl group per Golgi or tubular-endosome SNARE.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions import translation as tr
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_zdhhc7 import active, acyl_c, coa
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class SyntaxinSorting(Component):
    source = (
        "Q8N4C7 PMID 30254024 including Fig S5. Golgi ZDHHC7 "
        "activity on STX19 reporter, S-acylation supports tubular "
        "recycling endosome targeting and stability. Choose the final "
        "limiting palmitate transfer on an otherwise competent "
        "chain. Other marks implicit. Borrow GLUT4 1/T unit-input "
        "transfer and SNAP25 2 T transit. No specific EGFR direction "
        "inferred. Assume acylated forms stable and protons buffered."
    )
    enzyme: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    golgi: Stock = reads_amount(U)
    tubular: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    transit = parameter(0.5 / T, nonnegative=True)
    mark = cycle(rate=activity * enzyme * donor * chain,
                 per_cycle=[move(1, donor, released), move(1, chain, golgi)], publish_extent=True)
    arrive = flow(source=golgi, target=tubular, rate=transit * golgi, publish_total=True)


message, inactive, busy, chain, golgi, tubular = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "stx19_mrna", "inactive_stx19_mrna", "stx19_ribosomes", "soluble_stx19",
        "golgi_acylated_stx19", "tubular_endosomal_stx19",
    )
)
parts: tuple[Component, ...] = (
    tr.MessageDecay(message=message, inactive=inactive).named("stx19_decay"),
    tr.Translation(message=message, free=tr.free, engaged=busy, product=chain).named("translate_stx19"),
    SyntaxinSorting(enzyme=active, chain=chain, donor=acyl_c, released=coa, golgi=golgi, tubular=tubular),
    Access(pool=chain).named("stx19_access"),
    degradation(chain, 0.2 / T, source="Assume a 5 T mean pre-targeting lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
