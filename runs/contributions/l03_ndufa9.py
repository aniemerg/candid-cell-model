"""CORUM-2905 and Q16795. NDUFA9 closes the matrix-membrane arm junction.

CORUM-2905 (PMID 12941961, muscle mitochondria of complex I patients)
lists an assembly intermediate with ND1, the NDUFS2:S3:S7 Q module and
NDUFA9. The abstract proposes that the shared subcomplexes are assembly
intermediates. PMID 23223238 (Stroud 2013, HEK293T NDUFA9 knockout,
abstract read) finds impaired complex I, no growth in galactose, and a
subcomplex of membrane-arm subunits without matrix-arm markers.
Re-expression restores assembly. NDUFA9 is assigned to a late step that
stabilizes the junction between the arms.

In this cell the methylated Q module, new ND1 and the complementary set
join by an unaided route (l03_ndufs2) or from TIMMDC1 (l02_timmdc1_nd1).
Both routes used to finish at once. They now form a loose set. One free
NDUFA9 closes it and passes it to the ND3 and ND6 steps of l03_fastkd4.
An unclosed set comes apart into its three inputs, so ND1 is again
exposed to AFG3L2 and the Q module waits again.

Another component sees fewer sets reach ACP, l10_complex_i and NADH
oxidation when NDUFA9 is short, with more ND1 retired. Each closed set
keeps one NDUFA9 until the core is retired with it. NDUFA9 has no
catalysis here. UniProt Q16795 (2026_04, read) records one FAD bound
per subunit and states that the subunit is believed not to take part
in catalysis; l03_ndufa9_fad loads that flavin onto an apo cohort.

Niu PMID 35579278 EV2 Tab3 row 5943: 2.35e6 copies per hepatocyte, total,
not mapped to U. Mathieson PMID 29449567 Data 2 row 2948: half-lives
121.034 and 117.96 h, total protein. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_fastkd4 import partners
from runs.contributions.l03_ndufs2 import loose, marked, rest
from runs.contributions.l03_trmt61b import nd1_protein
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class JunctionClosure(Component):
    source = (
        "PMID 23223238 gives the requirement, not a rate. Assumed: "
        "closure at 1/(U T) as for the other complex I joins here, and "
        "0.2/T separation of an unclosed junction, so about five of six "
        "loose sets close at 1 U free NDUFA9. Separation returns all "
        "three inputs intact. No leak of finished enzyme without NDUFA9."
    )
    clamp: Stock = reads_amount(U)
    loose: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    module: Stock = reads_amount(U)
    nd1: Stock = reads_amount(U)
    rest: Stock = reads_amount(U)
    closing = parameter(1 / (U * T), nonnegative=True)
    parting = parameter(0.2 / T, nonnegative=True)
    close = cycle(rate=closing * clamp * loose,
                  per_cycle=[move(1, loose, closed), spend(1, clamp)], publish_extent=True)
    part = cycle(rate=parting * loose,
                 per_cycle=[spend(1, loose), form(1, module), form(1, nd1), form(1, rest)],
                 publish_extent=True)


free = cell.stock(matrix, "free_ndufa9", U)
# Hepatocyte mean of the two replicates at the 10 min/T mapping used for
# the other complex I subunits. Total-protein proxy for free NDUFA9.
loss = 0.693147 / (119.497 * 6 * T)
parts: tuple[Component, ...] = (
    JunctionClosure(clamp=free, loose=loose, closed=partners, module=marked,
                    nd1=nd1_protein, rest=rest).named("l03b_ndufa9_junction_closure"),
    Access(pool=loose).named("l03b_complex_i_loose_junction_access"),
    Access(pool=free).named("l03b_free_ndufa9_access"),
    synthesis(free, loss * (1 * U), source="Assume delivery balancing loss at 1 U free. No Translation makes it."),
    degradation(free, loss, source="Total hepatocyte NDUFA9 half-life proxy above."),
)
# Illustrative: with ND1 translation and Q modules present, lower free
# NDUFA9 and compare closed sets, retired ND1 and complex I core.
start: dict[Stock, Quantity] = {free: 1 * U}
