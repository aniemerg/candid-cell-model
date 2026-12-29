"""MAGI2 Q86UL8. PMID 11526121 identifies the first PDZ domain
as an ADRB1 tail binder and enhanced agonist-dependent uptake in
coexpressing cells. Follow only that increment during the occupied
surface pulse defined by l06_adrb1, with no basal uptake estimate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l06_adrb1 import surface
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ScaffoldUptake(Component):
    source = (
        "Assume one available PDZ site per MAGI2. Count only capture "
        "into an uptake pit as leaving the Gs-accessible fraction. "
        "Assume capture within 1 T at 1 U scaffold, equal 1/T escape "
        "and uptake rates, and 5 T mean return under sustained occupancy."
    )
    free: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    pit: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    dissociation = parameter(1 / T, nonnegative=True)
    uptake = parameter(1 / T, nonnegative=True)
    recycle = parameter(0.2 / T, nonnegative=True)
    recruit = cycle(rate=capture * free * receptor,
                    per_cycle=[move(1, receptor, pit), spend(1, free)])
    escape = cycle(rate=dissociation * pit,
                   per_cycle=[move(1, pit, receptor), form(1, free)])
    enter = cycle(rate=uptake * pit,
                  per_cycle=[move(1, pit, internal), form(1, free)], publish_extent=True)
    restore = flow(source=internal, target=receptor, rate=recycle * internal)


free = cell.stock(cytosol, "magi2_pdz1_available", U)
pit = cell.stock(cytosol, "magi2_adrb1_pit", U)
internal = cell.stock(cytosol, "adrb1_internalized", U)
parts: tuple[Component, ...] = (
    ScaffoldUptake(free=free, receptor=surface, pit=pit, internal=internal),
    Access(pool=pit).named("magi2_adrb1_pit_access"),
)
# For equal surface delivery compare Gs exchange across scaffold pulses.
# Count surface + pit + internal for ADRB1, free + pit for MAGI2.
start: dict[Stock, Quantity] = {free: 0 * U, pit: 0 * U, internal: 0 * U}
