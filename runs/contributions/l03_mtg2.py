"""Q9H4K7 RHEA:19669 and PMC7430652, human GTPBP5 supports
16S methylation. Test assisted MRM2 activity on MTERF4:NSUN4-bound
particles. Direct MRM2 reactions retain their existing background.
Only the added path accounts explicitly for SAM and GTP.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_mettl8 import sam, sah
from runs.contributions.l03_mto1 import gdp
from runs.contributions.l06_mterf4 import exposed, modified, mrm2
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_respiration import phosphate
from runs.contributions.l12_mocs1 import gtp
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AssistedModification(Component):
    source = (
        "One matrix-facing MTG2 per exposed particle. Assume one GTP "
        "hydrolysis coupled to release after one MRM2 methyl transfer "
        "with buffered water and protons. Borrow MTERF4 unit association "
        "and processing times, assuming 1 U donor and fuel midpoints."
    )
    factor: Stock = reads_amount(U)
    open_lsu: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    writer: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    fuel: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(
        rate=binding * factor * open_lsu,
        per_cycle=[spend(1, factor), move(1, open_lsu, bound)],
    )
    release = cycle(
        rate=activity * bound * writer * donor / (1 * U + donor) * fuel / (1 * U + fuel),
        per_cycle=[move(1, bound, marked), form(1, factor), move(1, donor, spent),
                   move(1, fuel, gdp), form(1, pi)], publish_extent=True,
    )


factor = cell.stock(matrix, "active_mtg2", U)
bound = cell.stock(matrix, "mtg2_bound_exposed_39s", U)
route = AssistedModification(factor=factor, open_lsu=exposed, bound=bound, marked=modified,
                             writer=mrm2, donor=sam, spent=sah, fuel=gtp, gdp=gdp, pi=phosphate)
parts: tuple[Component, ...] = (
    route, Access(pool=factor).named("mtg2_free_access"),
    synthesis(factor, 0 * U / T, source="Conditional imported MTG2 cohort."),
    degradation(factor, 0.05 / T, source="Borrow free GTPBP8 lifetime of 20 T."),
)
# Compare unit factor at high and low GTP. Each stalled particle
# withholds one dimer until release and subsequent marked exit.
start: dict[Stock, Quantity] = {factor: 0 * U, bound: 0 * U}
