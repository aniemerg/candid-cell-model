"""Vary LCMT2 at equal TYW5 input and follow donor competition with TYW3.
One tRNA scaffold and one CO2 accompany two SAM to SAH conversions.
Completion denotes side-chain chemistry only, without assuming charging.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l03_bbox1 import gas
from runs.contributions.l05_tyw5 import intermediate
from runs.contributions.l07_kmt2a import sam, sah
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class WybutosineCompletion(Component):
    source = (
        "Reactome 99 R-HSA-6783473, PMID 20739293: hydroxylated TYW5 "
        "product precedes LCMT2. Borrow dual methyl transfers and CO2 "
        "fixation from yeast TYW4 (PMC2685095). Model a single committed "
        "event including ester formation, without assigning order. Use "
        "rapid nucleocytosolic SAM exchange as in l12_tyw2. Assume 1/T "
        "turnover at 1 U acceptor, 4 U SAM and 1 U CO2. Effective linear "
        "donor dependence represents a limiting transfer, not cooperativity."
    )
    enzyme: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    carbon: Stock = reads_amount(U)
    activity = parameter(0.25 / (U * U * U * T), nonnegative=True)
    complete = cycle(rate=activity * enzyme * acceptor * donor * carbon,
                     per_cycle=[move(1, acceptor, modified), move(2, donor, spent),
                                spend(1, carbon)], publish_extent=True)


active = cell.stock(cytosol, "active_lcmt2", U)
modified = cell.stock(cytosol, "trna_phe_ohyw", U)
reaction = WybutosineCompletion(enzyme=active, acceptor=intermediate, modified=modified,
                               donor=sam, spent=sah, carbon=gas)
supply = synthesis(active, 0.1 * U / T, source="Assume unit steady supply matching TYW5.")
loss = degradation(active, 0.1 / T, source="Borrow 10 T lifetime from l05_tyw5.")
parts: tuple[Component, ...] = (reaction, supply, loss)
start: dict[Stock, Quantity] = {active: 1 * U, modified: 0 * U}
