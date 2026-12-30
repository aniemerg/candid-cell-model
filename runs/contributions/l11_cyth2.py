"""ARNO recruitment sequesters one ARF1-GTP but can activate many ARF1.

A supplied CYTH2 pulse extends the single-round l11_arf1 scenario. With
little free GTP, recruitment alone competes with COPI. Include docked
in both ARF1 and CYTH2 totals and count its guanine as bound. Only
exchange moves guanine across the free/bound boundary here.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l11_arf1 import active, inactive
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ArnoExchange(Component):
    source = (
        "Reactome R-HSA-8847880 Golgi membrane. PMID 21118813, full-length "
        "Arno on model membranes, positive feedback by ARF1-GTP. Assume "
        "permissive PH-domain lipids, one activator per GEF, rapid delivery "
        "of ARF1-GDP, negligible reverse exchange at high GTP/GDP. Borrow "
        "TRIP11 encounter and residence scales. At unit catalyst and GTP "
        "choose exchange matching the shared 1/T ARF1 access ceiling. "
        "Reuse l11_git2 and l10_cyclase allocation policies."
    )
    mobile: Stock = reads_amount(U)
    gef: Stock = reads_amount(U)
    on: Stock = reads_amount(U)
    off: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    binding = parameter(0.5 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    catalytic = parameter(1 / (U * U * T), nonnegative=True)
    dock = cycle(rate=binding * mobile * on,
                 per_cycle=[move(1, mobile, gef), spend(1, on)])
    leave = cycle(rate=release * gef,
                  per_cycle=[move(1, gef, mobile), form(1, on)])
    exchange = cycle(rate=catalytic * gef * off * donor,
                     per_cycle=[move(1, off, on), move(1, donor, displaced)],
                     publish_extent=True)


free = cell.stock(cytosol, "free_cyth2", U)
docked = cell.stock(cytosol, "golgi_cyth2_arf1_gtp", U)
route = ArnoExchange(mobile=free, gef=docked, on=active, off=inactive, donor=gtp, displaced=gdp)
supply = synthesis(free, 0 * U / T, source="Optional CYTH2 pulse with no further synthesis.")
loss = degradation(free, 0.1 / T, source="Assume 10 T free lifetime and protection when bound.")
parts: tuple[Component, ...] = (Access(pool=free).named("cyth2_recruitment_or_loss"), route, supply, loss)
start: dict[Stock, Quantity] = {free: 0 * U, docked: 0 * U}


# CYTH2 (UniProt Q99418, GO:0005085) supplies the cytosol pool read by ArnoExchange.
# Delay cytosolic competence by one effective folding step. Count each completed chain once
# after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "CYTH2", free, route="folding", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
