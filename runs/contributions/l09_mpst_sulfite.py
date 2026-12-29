"""R-HSA-9012721. Reuse l03_mpst capture and pyruvate formation
exactly once. Only the second half-reaction branches. Count one sulfur
on MPST and another in matrix sulfite per thiosulfate. Pyruvate extent
now includes both resolved fates plus net persulfide accumulation.
Compare TXN2 availability for PRDX3 and matrix sulfite export.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_mpst import active, held
from runs.contributions.l03_tst import sulfite, thio
from runs.contributions.l09_turnover import Access


class SulfiteResolution(Component):
    source = (
        "PMID 23698001 supports the human enzyme persulfide and favors "
        "thioredoxin. Use the Reactome sulfite branch at one tenth the "
        "TXN2 unit rate for a minor-route illustration, not a measured "
        "selectivity. Pool sulfite protonation states, protons buffered."
    )
    intermediate: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    activity = parameter(0.1 / (U * T), nonnegative=True)
    resolve = cycle(rate=activity * intermediate * acceptor,
                    per_cycle=[move(1, intermediate, enzyme), move(1, acceptor, product)],
                    publish_extent=True)


parts: tuple[Component, ...] = (
    Access(pool=held).named("mpst_persulfide_access"),
    SulfiteResolution(intermediate=held, enzyme=active, acceptor=sulfite, product=thio),
)
start: dict[Stock, Quantity] = {}
