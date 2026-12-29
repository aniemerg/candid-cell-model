"""Supply chargeable Tyr tRNA from a finite nuclear exon-pair cohort.

Q9Y3I0 GO:0170057 IDA 775927 and GO:0006388. PMID 38493148 supports
a human RTCB activation step assisted by Archease. Count the net GTP
cost once per completed pair and assume preassembled active ligase and
permissive cofactors. doi:10.1016/j.febslet.2014.09.001 describes human
intron-containing Tyr precursors. Track only pairs with otherwise complete
maturation. Unpaired fragments and the intron are outside this pulse.

Supply 0.5 U paired exon equivalents instead of adding mature Tyr tRNA.
One completed RNA leaves each pair. Use rapid nucleotide exchange with
cytosol and a separate export delay. Include joined RNA and pairs in
the common free, mischarged and charged Tyr tRNA balance. The mature
product uses the existing YARS1 route with its own ATP requirement.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions import l05_dtd1 as tyr
from runs.contributions.l03_pde1a import gmp
from runs.contributions.l10_cyclase import gtp
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class ExonLigation(Component):
    source = "Q9Y3I0. Assume one T per pair at unit GTP and enzyme, one T export as for ACTB."
    enzyme: Stock = reads_amount(U)
    pairs: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    exported: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    transport = parameter(1 / T, nonnegative=True)
    ligate = cycle(
        rate=activity * enzyme * pairs * donor,
        per_cycle=[spend(1, pairs), spend(1, donor), form(1, joined), form(1, spent), form(1, ppi)],
        publish_extent=True,
    )
    export = flow(source=joined, target=exported, rate=transport * joined, publish_total=True)


active = cell.stock(nucleus, "active_rtcb_complex", U)
pairs = cell.stock(nucleus, "tyr_exon_pairs", U)
joined = cell.stock(nucleus, "ligated_tyr_trna", U)
start: dict[Stock, Quantity] = {active: 0.25 * U, pairs: 0 * U, joined: 0 * U}
reaction = ExonLigation(
    enzyme=active, pairs=pairs, joined=joined, exported=tyr.free, donor=gtp, spent=gmp, ppi=tyr.ppi,
)
parts: tuple[Component, ...] = (
    synthesis(active, 0.025 * U / T, source="Borrow DTD1-scale assembly and import."),
    degradation(active, 0.1 / T, source="Assume DTD1-scale mean lifetime of 10 T."), reaction,
)
