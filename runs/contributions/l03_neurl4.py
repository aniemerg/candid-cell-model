"""Q96JN8, PMID 22441691. Select centrosome-accessible mobile
CP110 for NEURL4-dependent ubiquitination. Keep pre-existing caps
and CEP97-bound chains excluded. Treat NEURL4 as an adaptor with
a competent ligase partner. Neither direct catalysis nor specific
HERC2 assignment is assumed.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount,
    share, spend,
)
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_turnover import Access, Process, free
from runs.contributions.l12_cp110 import cp110
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class NeurlCapture(Component):
    source = (
        "One accessible CP110 per adaptor. Assume one T capture "
        "and release at unit partners, with one donor package per "
        "commitment as for MPP9. Ubiquitin recycling outside pulse."
    )
    adaptor: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    package: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    capture = cycle(rate=association * adaptor * client,
                    per_cycle=[move(1, client, held), spend(1, adaptor)])
    leave = cycle(rate=release * held,
                  per_cycle=[move(1, held, client), form(1, adaptor)])
    tag = cycle(rate=transfer * held * package,
                per_cycle=[move(1, held, tagged), spend(1, package), form(1, adaptor)],
                publish_extent=True)


active, held, tagged, busy, retired = (
    cell.stock(cytosol, name, U) for name in (
        "centrosomal_neurl4_ligase", "neurl4_cp110", "tagged_cp110", "proteasome_cp110", "cp110_fragments",
    )
)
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
    NeurlCapture(adaptor=active, client=cp110, held=held, package=donor, tagged=tagged),
    Access(pool=active).named("neurl4_access"),
    Access(pool=held).named("neurl4_cp110_access"),
    Delivery(extracted=tagged, available=free, occupied=busy).named("deliver_cp110"),
    Process(bound=busy, free=free, products=retired).named("process_cp110"),
    degradation(active, 0.05 / T, source="Conditional pulse with MPP9 ligase lifetime while free."),
    SharedDraw(pool=busy).named("cytosol_proteasome_cp110_shared_draw"),
)
# Compare CEP97 recapture at equal mobile CP110. Each commitment
# retains one chain across tagged, processing and fragment states.
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, held, tagged, busy, retired)}
