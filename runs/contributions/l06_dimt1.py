"""Supply a distinct nuclear precursor pulse outside ordinary processome
output. Compare DIMT1 depletion with catalytic loss. Both occupied states
count toward enzyme and small subunit totals. Four SAH per marked exit
plus four per remaining marked particle account for the methyl budget.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l04_wbscr22 import waiting
from runs.contributions.l07_kmt2a import sam, sah
from runs.nuclear_inventory import cell, nucleus
from runs import expression_sources
from runs.protein_turnover import degradation


class EarlyDimethylation(Component):
    source = (
        "Q9UNQ2 RHEA:42780, PMID 25851604: human DIMT1 protein and "
        "its dimethylation activity have separable consequences for "
        "small subunit maturation. Pool four SAM transfers across two "
        "adenosines, without partial intermediates. Assume this pulse "
        "continues to WBSCR22 processing regardless of marking. Borrow "
        "l04_wbscr22 1 T capture at unit enzyme, 1 T modification at "
        "4 U SAM, 1 T release and 2/T access. No claim of obligatory "
        "physical handoff or a strict order across all particles."
    )
    free: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    activity = parameter(0.25 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    enzyme_access = share(free, capacity=ceiling * free, grant=proportional)
    exits = share(bound, capacity=ceiling * bound, grant=proportional)
    engage = cycle(rate=capture * free * precursor,
                   per_cycle=[move(1, precursor, bound), spend(1, free)])
    methylate = cycle(rate=activity * bound * donor,
                      per_cycle=[move(1, bound, marked), move(4, donor, spent)], publish_extent=True)
    finish = cycle(rate=release * bound, per_cycle=[move(1, bound, delivered), form(1, free)])
    finish_marked = cycle(rate=release * marked,
                          per_cycle=[move(1, marked, delivered), form(1, free)], publish_extent=True)


active = cell.stock(nucleus, "active_dimt1", U)
precursor = cell.stock(nucleus, "dimt1_eligible_pre40s", U)
bound = cell.stock(nucleus, "dimt1_bound_pre40s", U)
marked = cell.stock(nucleus, "dimt1_bound_dimethylated_pre40s", U)
processing = EarlyDimethylation(free=active, precursor=precursor, bound=bound, marked=marked,
                                delivered=waiting, donor=sam, spent=sah)
# DIMT1 (UniProt Q9UNQ2, GO:0032040) supplies the nucleus pool read by EarlyDimethylation.
# Combine folding and nuclear delivery into one effective transit. Assume one available site
# per mature chain, with any partners permissive.
# Select this gene in expression_sources.DETAILED for finite mRNA and shared ribosomes.
from runs.protein_lifetimes import lifetime as measured_lifetime

life_dimt1 = measured_lifetime("DIMT1", active)
expression_birth = expression_sources.supply(
    "DIMT1", life_dimt1.arrival, life_dimt1.input(0.1 * U / T, 0.1 / T),
    source='Assume 1 U idle steady state.',
    route="nuclear", existing_message=True,
)
loss = life_dimt1.retire(0.1 / T, source="Borrow 10 T free lifetime from WBSCR22.")
parts: tuple[Component, ...] = (processing, *expression_birth.parts, loss)
start: dict[Stock, Quantity] = {active: 1 * U, precursor: 0 * U, bound: 0 * U, marked: 0 * U}
start.update(expression_birth.start)
parts = (*parts, *life_dimt1.acquisition)
start.update(life_dimt1.start)
