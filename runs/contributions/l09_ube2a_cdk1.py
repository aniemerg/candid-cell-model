"""GP-P49459-0061631. CDK1 and CDK2 also switch UBE2A on, peaking in G2/M.

PMID 11953320 (Sarcevic et al. 2002, human RAD6A, abstract read): CDK1
and CDK2 phosphorylate Ser120 in vitro and raise conjugation 4-fold.
In cells the phosphorylation peaks in G2/M together with ubiquitinated
H2B. S120A and S120T lose activity, S120D gains 3-fold.

l09_ube2a_s120 marks Ser120 through CDK9 only. The nuclear cyclin
E1-CDK2 of l04_cdk2 and the nuclear cyclin B1-CDK1 of l04_rnmt_t77 now
act on the same free UBE2A pool and fill the same phosphorylated form,
so no second UBE2A state is made and l09_ube2a_s120 keeps the
phosphatase. That form also loads from the doubly charged UBA1 of
l09_nuclear_reload, as plain UBE2A does. Kinases are read and kept.
One ATP is spent per phosphate.

Compare H2BK120ub by the fast route with the mitotic kinase at 0 and
1 U and equal ubiquitin. Cyclin E1-CDK2 forms in the default cell, so
the phosphorylated share rises there too. CDK1 starts at zero.
Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l04_cdk2 import active as cyclin_e1_cdk2
from runs.contributions.l04_rnmt_t77 import pair as cyclin_b1_cdk1
from runs.contributions.l09_nuclear_reload import double
from runs.contributions.l09_per2 import E2Exchange
from runs.contributions.l09_ube2a import adenylate, free
from runs.contributions.l09_ube2a_s120 import p_charged, p_free
from runs.contributions.l10_exchange import adp_c, atp_c


class CdkSer120(Component):
    source = (
        "PMID 11953320 for site and kinases, no rate in the abstract. "
        "Assume the 1/(U U T) scale given to CDK9 in l09_ube2a_s120 for "
        "both, so the kinase amount sets the difference. The cyclin used "
        "in the paper was not checked. Cyclin A2 pairs are left out. "
        "Marking is limited to uncharged UBE2A."
    )
    kinase: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    mark = cycle(rate=activity * kinase * plain * atp,
                 per_cycle=[move(1, plain, marked), move(1, atp, adp)], publish_extent=True)


parts: tuple[Component, ...] = (
    CdkSer120(kinase=cyclin_e1_cdk2, plain=free, marked=p_free, atp=atp_c,
              adp=adp_c).named("l09_cdk2_ube2a_s120"),
    CdkSer120(kinase=cyclin_b1_cdk1, plain=free, marked=p_free, atp=atp_c,
              adp=adp_c).named("l09_cdk1_ube2a_s120"),
    E2Exchange(donor=double, acceptor=p_free, released=adenylate,
               loaded=p_charged).named("l09_dual_uba1_charge_ube2a_ps120"),
)
start: dict[Stock, Quantity] = {}
