"""R-HSA-6786854. Human mitochondrial reference NC_012920.1,
light strand MT-TE followed by MT-ND6 in transcription order.
Choose an input with residual upstream RNA and the ND6 body.
As for RNA19 assume RNase P first. Leave ND6 end refinement to
its existing processing pathway. Assume CCA before MTO1 here.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l03_trnt1 as ends
from runs.contributions.l03_fastkd2 import pre6
from runs.contributions.l03_mto1 import precursor
from runs.contributions.l03_prorp import LeaderRelease, paired, prorp, primary, rna19, precursor as lys
from runs.contributions.l03_rna19 import TrailerRelease, elac2, held
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


leader, joined, cut, first, second = (
    cell.stock(matrix, name, U) for name in (
        "released_glu_leader", "mt_glu_nd6",
        "mt_glu_trimmed", "mt_glu_plus_c", "mt_glu_plus_cc",
    )
)
# Reuse Leu rates without a measured selectivity. Each split adds
# one FASTKD2 client independently of CTP status. Each complete
# Glu end costs two CTP and one ATP before wobble modification.
parts: tuple[Component, ...] = (
    LeaderRelease(reader=paired, nuclease=prorp, precursor=primary,
                  competitor1=rna19, competitor2=lys, leader=leader, trimmed=joined).named("light_glu_first_cut"),
    TrailerRelease(enzyme=elac2, platform=held, joined=joined, trna=cut,
                   message=pre6).named("light_glu_second_cut"),
    ends.MatrixEndCompletion(enzyme=ends.active, platform=ends.held, initial=cut, first=first, second=second,
                             mature=precursor, ctp=ends.ctp_m, atp=ends.atp_m,
                             ppi=ends.ppi).named("glu_end_completion"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (leader, joined, cut, first, second)}
