"""Q9UNK9 RHEA:85011 PMID 32732418. Weak terminal cyclic
phosphatase activity. Select the full curated net hydrolysis
case, tracking a linear phosphate between water additions
without assigning its position. Test access of ER-associated
ANGEL1 to the cytosolic CCA-deficient Tyr cohort by hypothesis.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions.l05_angel2 import cyclic, hydroxyl, phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TerminalHydrolysis(Component):
    source = (
        "Assume rapid Mg exchange, buffered water and protons. "
        "Use one tenth of ANGEL2's unit-input rate for each "
        "hydrolysis to explore weak activity. Setting the second "
        "coefficient to zero isolates ring opening. Share original "
        "end allocation with ELAC1 and ANGEL2."
    )
    enzyme: Stock = reads_amount(U)
    end: Stock = reads_amount(U)
    linear: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    opening = parameter(0.1 / (U * T), nonnegative=True)
    hydrolysis = parameter(0.1 / (U * T), nonnegative=True)
    open_ring = flow(source=end, target=linear, rate=opening * enzyme * end, publish_total=True)
    clean = cycle(
        rate=hydrolysis * enzyme * linear,
        per_cycle=[move(1, linear, ready), form(1, pi)], publish_extent=True,
    )


active = cell.stock(cytosol, "er_associated_angel1", U)
linear = cell.stock(cytosol, "tyr_end_linear_phosphate", U)
route = TerminalHydrolysis(enzyme=active, end=cyclic, linear=linear, ready=hydroxyl, pi=phosphate_c)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Optional accessible ER cohort."),
    degradation(active, 0.1 / T, source="Borrow ANGEL2 10 T lifetime."),
)
# Compare TRNT1 delivery at fixed cyclic ends. Opened ends equal
# retained linear intermediates plus Pi released by this route.
start: dict[Stock, Quantity] = {active: 0 * U, linear: 0 * U}
