"""PMID 12837247 localizes CLASP1 to the outer corona. Avoid
transferring the truncated protein's bundling phenotype to native
CLASP1. PMID 19733075 reports motor-independent CENP-E targeting
of CLASPs and spindle microtubule turnover. Model recruitment only,
without assigning depolymerase activity to CLASP1.

Compare CLIP-dependent tip protection and Ska capture at fixed
available CLASP1 and CENP-E, with or without targeting. Each local
unit carries one CLASP1 and one previously attached KMN. CENP-E
is a dilute encounter cue and remains available for motility.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_cenpe import attached, motor
from runs.contributions.l01_clasp1 import free
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CoronaClasp(Component):
    source = (
        "Choose a subset of attached sites with no simultaneous Ska "
        "occupancy. Assume transient delivery by CENP-E without its "
        "ATPase step, half response at 1 U. Borrow CLASP1 effective "
        "capture 1/(U T) and 2 T residence."
    )
    delivery: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    target = cycle(rate=capture * adaptor * sites * delivery / (1 * U + delivery),
                   per_cycle=[move(1, sites, local), spend(1, adaptor)], publish_extent=True)
    depart = cycle(rate=release * local, per_cycle=[move(1, local, sites), form(1, adaptor)])


local = cell.stock(cytosol, "attached_kmn_clasp1", U)
parts: tuple[Component, ...] = (
    Access(pool=free).named("clasp1_localization_access"),
    CoronaClasp(delivery=motor, adaptor=free, sites=attached, local=local),
)
start: dict[Stock, Quantity] = {local: 0 * U}
