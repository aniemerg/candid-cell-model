"""Additional S0-S1 palmitoylation enters the same APT1 versus BK exit decision.

Pulse retained chains at equal ZDHHC22 and compare K efflux. Count four
chains per tetramer and one CoA per transfer by either enzyme.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share
from runs.contributions.l01_naa80 import coa
from runs.contributions.l03_bbox1 import acyl_c
from runs.contributions.l11_zdhhc22 import retained, modified
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BKAcylation(Component):
    source = (
        "Q8IYP9 RHEA:36683 PMID 22399288 BK surface expression and "
        "S0-S1 acylation in HEK293 cells. Assume equivalent access to "
        "one effective site per retained chain in the secretory pathway, "
        "with independent contributions, no inferred order of action. "
        "Borrow ZDHHC22 unit-input kinetics and two pools/T access."
    )
    enzyme: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    labeled: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(chain, capacity=limit * chain, grant=proportional)
    addition = parameter(1 / (U * U * T), nonnegative=True)
    attach = cycle(rate=addition * enzyme * chain * donor,
                   per_cycle=[move(1, chain, labeled), move(1, donor, released)], publish_extent=True)


active = cell.stock(cytosol, "secretory_active_zdhhc23", U)
parts: tuple[Component, ...] = (
    BKAcylation(enzyme=active, chain=retained, labeled=modified, donor=acyl_c, released=coa),
    synthesis(active, 0 * U / T, source="Pulse to resolve contribution beyond ZDHHC22."),
    degradation(active, 0.05 / T, source="Assume 20 T lifetime as for ZDHHC22."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
