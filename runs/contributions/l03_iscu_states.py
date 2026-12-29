"""GP-Q9H1K1-0044572. ISCU sits in two conformations and HSCB holds one of them.

PMID 23940031 (Cai, Markley and colleagues 2013, human proteins, NMR
and in vitro assembly; abstract read) finds that ISCU interconverts
between a structured (S) and a disordered (D) state, that NFS1 and the
NFS1:ISD11 complex bind preferentially the D state, that clusters
assemble on ISCU faster with NFS1:ISD11 than with NFS1 alone, and that
mtHSP70 prefers the D state while the co-chaperone HSC20 (HSCB) prefers
the S state.

The cell makes free matrix ISCU in l03_iscu and lets two copies join a
partner complement to finish the assembly machinery that l01_niaufx
then uses to build clusters. The conformational partition was missing:
all free ISCU counted as competent.

Here free ISCU is the D state that joins the desulfurase machinery, it
exchanges with a structured cohort, and HSCB of l03_ndufs8 binds that
structured cohort reversibly. Another component sees two linked
effects. More ISCU held as S, or held by HSCB, means fewer complements
assembled, so l01_niaufx builds fewer transferable clusters for
aconitase, NDUFV1, NDUFS1, NDUFS7, NDUFS8 and METTL17. At the same
time, the structured cohort takes HSCB away from the cluster handoffs
of l02_hscb, l02_hscb_rieske and l03_ndufs8, which draw on the same
free co-chaperone.

ISCU is conserved across the disordered, structured and HSCB-bound
forms. The free ISCU cohort starts empty in l03_iscu, so the default
cell is unchanged. The faster assembly with NFS1:ISD11, the mtHSP70
preference and the acceleration of its ATPase by HSC20 with ISCU are
named and not implemented: this cell pools the desulfurase complex and
charges one lumped ATP per handoff. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_iscu import mature
from runs.contributions.l03_ndufs8 import hscb
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class ConformationalPartition(Component):
    source = (
        "PMID 23940031 for the two states and for which partner prefers "
        "which; the NMR work gives no rate or population in these units. "
        "Assumed: equal 1/T interconversion, so half of unbound ISCU is "
        "structured at rest, and HSCB binding at 1/(U T) with a 1 T "
        "residence, the encounter and release scale of the cluster "
        "handoffs in l03_ndufs8. Only the disordered form is taken as "
        "competent for the machinery, a limiting case: the paper reports "
        "a preference, not exclusivity."
    )
    disordered: Stock = reads_amount(U)
    structured: Stock = reads_amount(U)
    helper: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    folding = parameter(1 / T, nonnegative=True)
    unfolding = parameter(1 / T, nonnegative=True)
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    fold = cycle(rate=folding * disordered,
                 per_cycle=[move(1, disordered, structured)], publish_extent=True)
    unfold = cycle(rate=unfolding * structured,
                   per_cycle=[move(1, structured, disordered)], publish_extent=True)
    bind = cycle(rate=on * structured * helper,
                 per_cycle=[move(1, structured, held), spend(1, helper)], publish_extent=True)
    release = cycle(rate=off * held,
                    per_cycle=[move(1, held, structured), form(1, helper)])


structured = cell.stock(matrix, "structured_iscu", U)
held = cell.stock(matrix, "hscb_structured_iscu", U)
parts: tuple[Component, ...] = (
    ConformationalPartition(disordered=mature, structured=structured, helper=hscb,
                            held=held).named("l03b_iscu_conformational_partition"),
    Access(pool=structured).named("l03b_structured_iscu_access"),
    Access(pool=held).named("l03b_hscb_structured_iscu_access"),
)
# Free ISCU and free HSCB keep their owners' policies in l03_iscu and
# l03_ndufs8. Illustrative: supply ISCU precursor and compare assembled
# complements and new clusters as HSCB varies.
start: dict[Stock, Quantity] = {structured: 0 * U, held: 0 * U}
