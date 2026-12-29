"""O95620 RHEA:53348 in the biosynthetic direction. Test the
annotated NADH alternative only for an all-U20a waiting cohort.
The site assignment is supported by yeast Dus4p (PMID 14970222).
Dual donor use in human DUS1L (PMID 39354220) motivates testing
the possibility here but does not measure DUS4L donor preference.

Set activity to 4/(U² T) to assume equal dilute efficiency with
the NADPH route. Default zero leaves NADH specificity unresolved.
One reduction per RNA, oxidizing only the selected donor. Compare
LDH4 and DUS1L at fixed waiting plus completed RNA. Borrow 2/T
allocation for two unit donor hazards at 0.25 U enzyme.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_dus4l import DLoopReduction, active, waiting, reduced
from runs.contributions.l06_ldh4 import nadh, nad
from runs.contributions.l09_turnover import Access


class NadDependentReduction(DLoopReduction):
    source = __doc__


parts: tuple[Component, ...] = (
    Access(pool=waiting).named("dus4l_donor_choice"),
    NadDependentReduction(active=active, waiting=waiting, reduced=reduced,
                          donor=nadh, spent=nad, activity=0 / (U * U * T)),
)
start: dict[Stock, Quantity] = {}
