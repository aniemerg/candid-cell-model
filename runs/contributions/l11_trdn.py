"""Test luminal restraint on the cardiac RyR2 cohort.

Compare discharge at matched free and CASQ2-bound calcium with varying
triadin. Restrained contains a ready tetramer, one triadin site and
one empty CASQ2 site pair. Relief by calcium creates singly occupied
CASQ2, so single + twice double remains the buffered calcium total.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_casq2 import vacant, single, stored
from runs.contributions.l12_cav12 import ready
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LuminalRestraint(Component):
    source = (
        "Q13061 PMID 15041652 cardiac RyR bilayers, luminal Ca "
        "20 micromolar to 5 mM. Reconstitution supports low-Ca "
        "restraint by calsequestrin with triadin and/or junctin. "
        "Assume permissive junctin and model a triadin-dependent "
        "inhibited configuration only at vacant CASQ2 pairs. This "
        "binary gate is a hypothesis, not measured occupancy. Assume "
        "1 T contact formation at unit partners, 2 T relaxation and "
        "the CASQ2 first-site rate for calcium-mediated relief. "
        "Contact release denotes relief of inhibition, not necessarily "
        "physical separation of the junctional proteins."
    )
    site: Stock = reads_amount(U)
    channel: Stock = reads_amount(U)
    buffer: Stock = reads_amount(U)
    restrained: Stock = reads_amount(U)
    calcium: Stock = reads_amount(U)
    filled: Stock = reads_amount(U)
    encounter = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    association = parameter(1 / (U * T), nonnegative=True)
    inhibit = cycle(rate=encounter * site * channel * buffer,
                    per_cycle=[move(1, channel, restrained), spend(1, site), spend(1, buffer)])
    relax = cycle(rate=off * restrained,
                  per_cycle=[move(1, restrained, channel), form(1, site), form(1, buffer)])
    relieve = cycle(rate=association * restrained * calcium,
                    per_cycle=[move(1, restrained, channel), form(1, site), move(1, calcium, filled)],
                    publish_extent=True)


site = cell.stock(cytosol, "junctional_triadin_sites", U)
restrained = cell.stock(cytosol, "casq2_trdn_restrained_ryr2", U)
parts: tuple[Component, ...] = (
    Access(pool=vacant).named("casq2_vacant_access"),
    Access(pool=restrained).named("triadin_ryr2_relief"),
    LuminalRestraint(site=site, channel=ready, buffer=vacant, restrained=restrained, calcium=stored, filled=single),
)
start: dict[Stock, Quantity] = {site: 0 * U, restrained: 0 * U}
