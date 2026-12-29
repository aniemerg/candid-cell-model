"""Resolve first-cut products of a defined K48 chain tracer.

Q8NBR6 GO:1990380 IDA 550254. PMC8550791 structures and biochemical
assays support five ubiquitin-binding sites and length-dependent exo
versus endo cleavage. Use the five-unit chain itself as the substrate.
No particular endogenous protein is assumed to carry such a chain.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share,
    spend,
)
from runs.contributions.l09_uba6 import ubiquitin
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Trimming(Component):
    source = (
        "PMC8550791. Track only distal removal from K48 pentaubiquitin. "
        "Stop at tetramers, without claiming shorter chains resist all "
        "hydrolysis. Assume water in excess and rapid equilibration of "
        "released monomers as in l09_ube2a. Choose the UCHL3 synthetic "
        "low-load scale for a 1 T mean first-cut time at unit enzyme."
    )
    active: Stock = reads_amount(U)
    penta: Stock = reads_amount(U)
    tetra: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    cut = cycle(
        rate=activity * active * penta,
        per_cycle=[spend(1, penta), form(1, tetra), form(1, free)],
        publish_extent=True,
    )


active = cell.stock(nucleus, "active_mindy2", U)
penta = cell.stock(nucleus, "k48_pentaubiquitin", U)
tetra = cell.stock(nucleus, "k48_tetraubiquitin", U)
trimming = Trimming(active=active, penta=penta, tetra=tetra, free=ubiquitin).named("mindy2_trimming")
class SharedDraw(Component):
    source = (
        "Default added so competing draws on one pool have a published split: "
        "proportional grants under two pool turnovers per T. Illustrative "
        "and replaceable. It binds only when combined demand exceeds it."
    )
    pool: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=ceiling * pool, grant=proportional)


parts: tuple[Component, ...] = (
    trimming,
    synthesis(active, 0.1 * U / T, source="Assume replacement at unit active enzyme."),
    degradation(active, 0.1 / T, source="Borrow UCHL3 synthetic 10 T lifetime."),
    SharedDraw(pool=tetra).named("nucleus_k48_tetraubiquitin_shared_draw"),
)
# For a pentamer pulse count 5*penta + 4*tetra + cut.extent before
# pooling monomers for UCHL1 retention, UBA6 and nuclear RAD6A use.
start: dict[Stock, Quantity] = {active: 1 * U, penta: 0 * U, tetra: 0 * U}
