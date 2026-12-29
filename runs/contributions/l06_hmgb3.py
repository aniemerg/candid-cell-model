"""An optional HMGB3 cohort competes for two nuclear DNA conformations.

At equal priming-site input and HMGB3, vary junction abundance. Follow
free factor and l06_primosome.reaction.occupy. Include masked sites in
the priming-site balance. Factor is free or in one of the two complexes.
No junction production, repair or change in DNA sequence modeled.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l06_primosome import site
from runs.nuclear_inventory import cell, nucleus


class DNAContact(Component):
    source = (
        "O15347 rows 35165 (junction binding, ISS), 35180 (DNA bending, "
        "TAS) and 35186 (nucleoplasm, IDA). UniProt O15347 Function "
        "suggests noncanonical and single-stranded DNA binding by similarity. "
        "Assume an exposed DNA patch on a priming site can be occupied "
        "instead of a junction. Exclusion while bound is a footprint "
        "hypothesis, with no known specific primosome interaction."
    )
    factor: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    association = parameter(2 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=association * factor * available,
        per_cycle=[spend(1, factor), move(1, available, occupied)], publish_extent=True,
    )
    detach = cycle(
        rate=release * occupied,
        per_cycle=[form(1, factor), move(1, occupied, available)], publish_extent=True,
    )


class DNAAccess(Component):
    source = "Proportional allocation above twice the assumed unit-input association rate."
    free: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    ceiling = parameter(4 / T, nonnegative=True)
    search = share(free, capacity=ceiling * free, grant=proportional)
    template = share(sites, capacity=ceiling * sites, grant=proportional)


free = cell.stock(nucleus, "free_hmgb3", U)
junction = cell.stock(nucleus, "available_four_way_junctions", U)
occupied = cell.stock(nucleus, "hmgb3_on_junction", U)
masked = cell.stock(nucleus, "hmgb3_on_priming_site", U)
binding = DNAContact(factor=free, available=junction, occupied=occupied).named("hmgb3_junction")
masking = DNAContact(factor=free, available=site, occupied=masked).named("hmgb3_mask")
parts: tuple[Component, ...] = (binding, masking, DNAAccess(free=free, sites=site))
# Closed synthetic pulse. Assume equal affinity, exchange on the same
# scale as primosome capture. Baseline adds no competing nuclear cohort.
start: dict[Stock, Quantity] = {free: 0 * U, junction: 0 * U, occupied: 0 * U, masked: 0 * U}
