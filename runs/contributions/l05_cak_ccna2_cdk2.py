"""R-HSA-187949. The CAK activation this cell gives cyclin A on CDK1,
given to it on CDK2 as well, where S-phase entry actually needs it.

l10_cak_cdk1_ccna takes a weakly paired cyclin A2:CDK1 and has the
CDK7:cyclin H:MAT1 trimer mark its activating threonine, after which
the pair holds together and is exported; unmarked pairs fall apart
four times faster than the usual escape, standing for the low
affinity of the unphosphorylated complex. l02_cdk4_release owns that
CAK pool and uses it on cyclin D1:CDK4, and l04b_cdk7_ser5 uses it on
Pol II, so three routes already share one trimer. The cell's CDK2 was
paired only with cyclin E1 (l04_cdk2), cyclin E2 (l05_ccne2) and
SPDYC (l06_spdyc); cyclin A2 went only to CDK1. This file adds the
cyclin A2:CDK2 form that the event names.

Enzyme and form: the same free CAK trimer, read and retained, marking
the activating threonine of CDK2 in a cyclin A2 pair. What the marked
form reaches: holding together at all. As on CDK1, the unmarked pair
dissociates quickly, so without CAK the subunits go back to their
pools and nothing accumulates; with CAK a stable active kinase does.

Which partner becomes limiting and what sees it: the CAK trimer is
now wanted by four reactions, so S-phase cyclin A2:CDK2 activation
competes with cyclin D1:CDK4 activation in G1, with cyclin A2:CDK1 in
G2 and with Pol II Ser5 marking, all on one pool; and every pair that
falls apart returns one cyclin A2 to the pool l01_fmnl2 shares with
the CDK1 route and one CDK2 to the pool cyclin E1, cyclin E2 and
SPDYC draw on. So this file makes cyclin A2 and CDK2 contested, which
is the point of adding it.

Absorbed or unresolved: the pairing itself is not resolved, exactly
as l10_cak_cdk1_ccna leaves it for CDK1, so the weakly paired cohort
arrives through an optional supply that is off by default and the
resting cell is unchanged. The activating residue is CDK2 Thr160 but
no residue is resolved in the model. The active kinase is given no
substrate here: RB1 phosphorylation in this cell belongs to the
cyclin E1:CDK2 route of l04_cdk2 and is left there rather than
duplicated, and the CDC25A, p27 and CDKN3 routes stay with their own
CDK2 forms. Rates are inherited unchanged from the CDK1 commitment,
whose own note says neither of its two references gives a usable
rate; nothing here is measured. Illustrative, not a prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_fmnl2 import cyclin
from runs.contributions.l02_cdk4_release import cak
from runs.contributions.l04_cdk2 import cdk2
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cak_cdk1_ccna import TLoopCommitment
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis


class CdkTwoCommitment(TLoopCommitment):
    source = (
        "Reactome R-HSA-187949 with the P51946 and P51948 trimer on a "
        "cyclin A2:CDK2 pair. Inherits the l10_cak_cdk1_ccna law "
        "unchanged: 1/(U² T) marking at unit CAK and ATP, borrowed "
        "there from l02_cdk4_release, and a 2/T fall-apart for the "
        "unmarked pair, four times the usual escape, standing for the "
        "low affinity of the unphosphorylated complex. No Thr14 or "
        "Tyr15 marks and no phosphatase on the activating threonine."
    )


pre = cell.stock(nucleus, "ccna2_cdk2_pre_t160", U)
active = cell.stock(nucleus, "active_ccna2_cdk2", U)
parts: tuple[Component, ...] = (
    CdkTwoCommitment(pre=pre, cak=cak, atp=atp_c, adp=adp_c, ready=active,
                     cyclin=cyclin, kinase=cdk2).named("l05_cak_ccna2_cdk2_t160"),
    # Marking and dissociation both draw on the weakly paired cohort.
    # The CAK trimer, cyclin A2 and free CDK2 keep their owners'
    # policies; the active pair has no spender yet.
    Access(pool=pre).named("l05_ccna2_cdk2_pre_t160_access"),
    synthesis(pre, 0 * U / T, source=(
        "Optional S-phase pulse of weakly paired subunits, off by "
        "default. Pairing itself is not resolved, as for CDK1 in "
        "l10_cak_cdk1_ccna."
    )),
)
start: dict[Stock, Quantity] = {pre: 0 * U, active: 0 * U}
