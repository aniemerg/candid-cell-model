"""Pre-surface VEGFR2 fate in an optional endothelial context.

Q9H920. PMID 26602861 supports interaction with immature VEGFR2,
increased ubiquitination and restricted surface expression.
Represent a pulse of immature receptor units in the ER membrane,
indexed by their cytosolic tails. Exclude pre-existing surface
receptor. Compare VEGFA165 capture and CADM4-dependent phosphate
release at matched precursor and extracellular input.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l05_cadm4 import surface
from runs.contributions.l09_fem1a import Recognition, donor
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class Vegfr2Delivery(Component):
    source = (
        "Assume only free precursor completes delivery. Pool maturation "
        "and surface transit with the 2 T delay used for NOTCH1. Hold "
        "tagged receptor outside export without inferring proteolysis."
    )
    precursor: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    maturation = parameter(0.5 / T, nonnegative=True)
    deliver = flow(source=precursor, target=surface, rate=maturation * precursor, publish_total=True)


active = cell.stock(cytosol, "er_active_rnf121", U)
precursor = cell.stock(cytosol, "er_immature_vegfr2", U)
bound = cell.stock(cytosol, "er_rnf121_vegfr2", U)
tagged = cell.stock(cytosol, "er_retained_ub_vegfr2", U)
# Borrow FEM1A encounter and escape rates and one donor package per
# receptor unit. Bound counts once toward RNF121 and receptor totals.
capture = Recognition(free=active, client=precursor, complexed=bound,
                      donor=donor, tagged=tagged).named("recognize_vegfr2")
parts: tuple[Component, ...] = (
    capture, Vegfr2Delivery(precursor=precursor, surface=surface),
    Access(pool=active).named("rnf121_access"), Access(pool=bound).named("rnf121_bound_access"),
    Access(pool=precursor).named("er_vegfr2_access"),
    synthesis(active, 0.05 * U / T, source="Match RNF103 membrane delivery."),
    degradation(active, 0.1 / T, source="Borrow RNF103 10 T free lifetime."),
)
start: dict[Stock, Quantity] = {active: 0.5 * U, precursor: 0 * U, bound: 0 * U, tagged: 0 * U}
