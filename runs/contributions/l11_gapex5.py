"""At fixed GLUT4 storage cohort and Rab31-GDP vary AP2 patch input.
Compare exocyst loading and CD-MPR export. Count GLUT4 rerouting as
an internal transfer. Track bound and free guanine nucleotides and
one phosphate per Rab reset.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l08_trarg1 import mobile, internal
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_gapvd1 import gef, gtp, gdp, phosphate_c
from runs.contributions.l11_rin3 import inactive, active


class GlutRetention(Component):
    source = (
        "Q14C86 PMID 17189207 adipocytes, Gapex-5 exchange on Rab31 "
        "and intracellular GLUT4 retention. Select basal accessible "
        "GAPVD1 before insulin-dependent redistribution. Assume a "
        "storage-to-endosome leg closing the TRARG1 return loop and "
        "one Rab31 hydrolysis per diverted unit. Borrow RIN3 exchange "
        "and CD-MPR unit sorting times. GAPVD1 supply and loss in "
        "l11_gapvd1. Buffer water and assume rapid Rab membrane exchange."
    )
    factor: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    storage: Stock = reads_amount(U)
    endosomal: Stock = reads_amount(U)
    exchange = parameter(1 / (U * U * T), nonnegative=True)
    sorting = parameter(1 / (U * T), nonnegative=True)
    load = cycle(rate=exchange * factor * resting * donor,
                 per_cycle=[move(1, resting, active), move(1, donor, displaced)], publish_extent=True)
    divert = cycle(rate=sorting * active * storage,
                   per_cycle=[move(1, active, resting), form(1, phosphate), move(1, storage, endosomal)],
                   publish_extent=True)


parts: tuple[Component, ...] = (
    Access(pool=inactive).named("rab31_exchange_access"),
    GlutRetention(factor=gef, resting=inactive, active=active, donor=gtp, displaced=gdp,
                  phosphate=phosphate_c, storage=mobile, endosomal=internal),
)
start: dict[Stock, Quantity] = {}
