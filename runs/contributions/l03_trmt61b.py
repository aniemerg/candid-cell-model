"""Q9BVS5 GO:0016433 and GO:0160107. PMID 23097428 reconstitutes
A58 methylation on human mt-tRNA Leu(UUR). PMID 27631568 identifies
16S m1A947. Supply an optional additional 16S cohort that enters
MTERF4 maturation after marking. This ordering is hypothetical and
does not impose obligatory marking on existing immature subunits.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l03_mettl8 import sam, sah
from runs.contributions.l06_mterf4 import immature
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DualMethylation(Component):
    source = (
        "Assume equal RNA affinities and rapid competitive occupancy. "
        "Use unit half saturation for each RNA alone and SAM. Choose "
        "one turnover per T at saturation to match the MTERF4 time "
        "scale. Allow four unit donor demands per T across writers."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    trna: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    rrna: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    limit = parameter(4 / T, nonnegative=True)
    access = share(donor, capacity=limit * donor, grant=proportional)
    mark_leu = cycle(
        rate=turnover * enzyme * donor / (1 * U + donor) * trna / (1 * U + trna + rrna),
        per_cycle=[spend(1, trna), spend(1, donor), form(1, marked), form(1, product)],
        publish_extent=True,
    )
    mark_lsu = cycle(
        rate=turnover * enzyme * donor / (1 * U + donor) * rrna / (1 * U + trna + rrna),
        per_cycle=[spend(1, rrna), spend(1, donor), form(1, particle), form(1, product)],
        publish_extent=True,
    )


active, trna, marked, rrna = (
    cell.stock(matrix, name, U) for name in
    ("active_trmt61b", "mt_leu_uur_unmarked", "mt_leu_uur_m1a58", "lsu_before_m1a947")
)
writer = DualMethylation(enzyme=active, donor=sam, product=sah, trna=trna,
                         marked=marked, rrna=rrna, particle=immature)
parts: tuple[Component, ...] = (
    writer,
    synthesis(active, 0.05 * U / T, source="Balance unit competent oligomer delivery."),
    degradation(active, 0.05 / T, source="Borrow METTL8 mean life of 20 T."),
)
# With unit 16S and dimer input vary tRNA from 0 to 1 U. Less early
# LSU entry is expected. The sum of both extents equals SAH made here.
start: dict[Stock, Quantity] = {active: 1 * U, trna: 0 * U, marked: 0 * U, rrna: 0 * U}
