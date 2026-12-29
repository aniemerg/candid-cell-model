"""Vary PRDX4 supply during peroxide production by ERO1B.

Track PDIA1 regeneration and GSSG formation. Subtract transfer extent
from peroxide capture to count retained and retired PRDX4 disulfides.
No cytosolic peroxide or mitochondrial reductants enter this route.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_ero1b import peroxide, reduced, oxidized
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LuminalPeroxidase(Component):
    source = (
        "Q13162 RHEA:62620. PMID 21145486 purified PRDX4 and PDI "
        "support peroxide-dependent oxidative folding. Count resolved "
        "PRDX4 disulfide equivalents rather than whole oligomers. "
        "Assume access to one reduced PDIA1 site, no hyperoxidation "
        "and buffered water. Match ERO1B 1/T unit-input scale for "
        "both encounters. Share each form with loss above two pools/T."
    )
    ready: Stock = reads_amount(U)
    linked: Stock = reads_amount(U)
    oxidant: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    ready_access = share(ready, capacity=ceiling * ready, grant=proportional)
    linked_access = share(linked, capacity=ceiling * linked, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    exchange = parameter(1 / (U * T), nonnegative=True)
    oxidize = cycle(rate=capture * ready * oxidant,
                    per_cycle=[move(1, ready, linked), spend(1, oxidant)], publish_extent=True)
    transfer = cycle(rate=exchange * linked * donor,
                     per_cycle=[move(1, linked, ready), move(1, donor, spent)], publish_extent=True)


ready = cell.stock(cytosol, "er_reduced_prdx4", U)
linked = cell.stock(cytosol, "er_prdx4_disulfide", U)
route = LuminalPeroxidase(ready=ready, linked=linked, oxidant=peroxide, donor=reduced, spent=oxidized)
parts: tuple[Component, ...] = (
    route, synthesis(ready, 0 * U / T, source="Optional preassembled PRDX4 pulse."),
    *(degradation(site, 0.1 / T, source="Borrow PDIA1 10 T lifetime independent of state.")
      for site in (ready, linked)),
)
start: dict[Stock, Quantity] = {ready: 0 * U, linked: 0 * U}
