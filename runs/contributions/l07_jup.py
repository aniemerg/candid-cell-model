"""A p53-dependent SFN promoter share for nuclear plakoglobin.

P14923 GO:0003713. PMID 23687381, human SCC9 chromatin association
and MCF-7 reporter data, supports p53-associated activation of 14-3-3
sigma. Treat recruitment to a p53-occupied site as an effective ordering.
No direct DNA affinity of JUP is inferred. Model the inducible increment
only. The junctional pool assumed by l01_dsc2 stays outside this pulse.

Offer 0.001 U receptive sites in a competent epithelial context and
supply active p53 with or without nuclear JUP. Each JUP-bound promoter
retains a p53 unit. Only double occupancy draws on the other-gene Pol II
allocation. Both binding steps use 2 T mean residence for illustration.
"""

from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l04_mnt, l04_nkx28, transcription as tx
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class SFNBinding(l04_nkx28.PromoterBinding):
    source = "PMID 23687381. Assume the same accessibility gate as AFP."


class JUPRecruitment(NucleosomeContact):
    source = "P14923. Reversible recruitment to the promoter-associated p53 cohort."


class SFNOutput(l04_mnt.MNTTemplate):
    source = "PMID 23687381. Track additional completed SFN RNA equivalents."


p53 = cell.stock(nucleus, "competent_p53_sets", U)
jup = cell.stock(nucleus, "available_nuclear_jup", U)
vacant = cell.stock(nucleus, "sfn_vacant", U)
bound = cell.stock(nucleus, "sfn_p53", U)
occupied = cell.stock(nucleus, "sfn_p53_jup", U)
message = cell.stock(nucleus, "sfn_induced_rna", U)
start: dict[Stock, Quantity] = {
    p53: 0 * U, jup: 0 * U, vacant: 0.001 * U, bound: 0 * U, occupied: 0 * U, message: 0 * U,
}
binding = SFNBinding(free=p53, vacant=vacant, bound=bound, opened=ac.opened, closed=ac.closed)
recruit = JUPRecruitment(reader=jup, free=bound, bound=occupied)
output = SFNOutput(
    productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
    available=occupied, message=message,
)
parts: tuple[Component, ...] = (
    RemodelerAccess(pool=bound).named("sfn_p53_access"), binding, recruit, output,
)
