"""Q9BQ52, PMID 21559454, PMC4289146 and NC_012920.1 annotations.
Select a mitochondrial MT-TM/MT-ND2 junction with both outer ends
processed. Assume leader-first order, buffered zinc and water.
Follow the two released chains through distinct end processing.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l03_mars2 import bare as uncharged
from runs.contributions.l03_mtnd2 import message
from runs.contributions.l03_rna19 import TrailerRelease, elac2, held
from runs.contributions.l03_nd1_tail import Nd1TailFormation, active as mtpap
from runs.contributions.l03_trnt1 import MatrixEndCompletion, active as trnt1, held as cca, ctp_m, atp_m, ppi
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class Nd2Tail(Nd1TailFormation):
    source = (
        "Use illustrative 15 and 50 adenylate endpoints and ATP "
        "response from ND1 for the ND2 long-tail template cohort. "
        "Do not infer a minimum translation-competent tail length."
    )


joined, cut, first, second, bare, short = (
    cell.stock(matrix, name, U) for name in (
        "mt_met_nd2_joined", "mt_met_before_cca", "mt_met_plus_c",
        "mt_met_plus_cc", "mt_nd2_before_tail", "short_tail_mt_nd2",
    )
)
parts: tuple[Component, ...] = (
    TrailerRelease(enzyme=elac2, platform=held, joined=joined, trna=cut, message=bare).named("met_nd2_cut"),
    MatrixEndCompletion(enzyme=trnt1, platform=cca, initial=cut, first=first, second=second,
                        mature=uncharged, ctp=ctp_m, atp=atp_m, ppi=ppi).named("met_end"),
    Nd2Tail(enzyme=mtpap, bare=bare, short=short, ready=message, atp=atp_m, ppi=ppi),
)
# At fixed joined input compare CTP scarcity with ATP scarcity.
# Each cut delivers one end to each route. TRNT1 consumes two
# CTP and one ATP before MARS2 access. MTPAP spends 50 ATP
# before this ND2 cohort can consume translation material.
start: dict[Stock, Quantity] = {s: 0 * U for s in (joined, cut, first, second, bare, short)}
