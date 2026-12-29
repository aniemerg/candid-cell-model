"""BRD3 and YEATS4 share the H3K18ac recruitment signal.

Q15059 IDA 430791 lists an H3K9me2/3 reader term. Its cited study
PMID 32895492 directly reports H3K18ac binding in vitro and co-occupancy
in human endoderm differentiation. Mol Cell S1097276508001573 reports
little H3K9me2 on BRD3-associated chromatin. Use the supported acetyl
route and leave the methyl contribution unresolved. DIGIT assistance
and cell-state-specific targeting are implicit in effective recruitment.

Supply 0.5 U l07_k18 donor and compare 0 versus 1 U BRD3. Follow
YEATS4, BRD4 and BRD3 occupancy plus free docks. Reader binding uses
one shared synthetic dock and preserves the K18 site. The structural
BRD3 cohort is closed over the short interval.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.acetylation import ReaderRecruitment, free_ac_docks
from runs.contributions.l07_k18 import k18ac
from runs.nuclear_inventory import cell, nucleus


class Brd3Recruitment(ReaderRecruitment):
    source = "PMID 32895492. Borrow BRD4 unit-input association and 2 T residence."


brd3 = cell.stock(nucleus, "free_brd3", U)
bound = cell.stock(nucleus, "brd3_k18_recruited", U)
start: dict[Stock, Quantity] = {brd3: 1 * U, bound: 0 * U}
recruitment = Brd3Recruitment(signal=k18ac, free=brd3, docks=free_ac_docks, recruited=bound)
parts: tuple[Component, ...] = (recruitment,)
