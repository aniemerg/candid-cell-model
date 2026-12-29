"""R-HSA-9941305. UST acts on a GlcA whose neighbouring GalNAc already
carries 6-O-sulfate, so this gives l12_ust's eligible pool a source: the
sulfation that qualifies it.

l12_ust transfers sulfate from PAPS to the uronate of chondroitin and
then exports the chain, drawing on a pool it calls prequalified GlcA
sites and noting, from PMID 16192264, that neighbouring GalNAc
sulfation influences acceptance. That pool had no producer. The event
claimed here names the acceptor exactly: GlcA-GalNAc-6-sulfate. In this
cell the 6-O-sulfate is now made by two transferases, CHST7 in
l01_chst7 and CHST3 in l05b_chst3, and their product had no consumer.
This connects the two.

What it changes. A chain position counted as GalNAc-6-sulfate becomes a
position counted as a UST-eligible uronate. That is a change of
accounting state, not a loss of the 6-O-sulfate: the sulfate stays on
the chain, and after UST acts the position is counted in the 2-O-
sulfated pool of l12_ust, which therefore carries both sulfates, the
disaccharide the literature calls a CS-D unit. The two pools count
different positions of one chain and must not be summed as if they were
separate sulfates.

What limits the step and what sees it. The 6-O-sulfation upstream, and
through it the PAPS pool l02_gal3st1 owns, which both transferases and
UST itself draw on: a doubly sulfated unit costs two PAPS, one at each
step, so the donor is debited twice along this route and the GAL3ST1 and
TPST2 branches feel both debits. Downstream, every qualified site then
faces the split l12_ust already models, between 2-O-sulfation and
export without it, so raising CHST3 or CHST7 raises both the secreted
2-O-sulfated chondroitin and the competition for PAPS that limits it.
With no 6-sulfation there are no eligible sites and UST has nothing to
act on, which is the conditionality the event implies.

Assumed. The qualification rate. Nothing measured says how quickly a
neighbouring uronate becomes an acceptor once the 6-sulfate is in place;
chemically the position is simply recognized, so this is fast, and the
1/T unit-input modification scale of l02_gal3st1 and l12_ust is borrowed
rather than invented. One eligible uronate per 6-sulfated GalNAc is an
accounting choice: real chains carry many disaccharides, and this cell
counts sites, not chains, as l01_chst7 and l12_ust both state. The
enzymes' relative contributions and the proteoglycan cores the event
lists are not resolved.

Implemented and parse-checked only. Not exercised in a run.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_chst7 import sulfated
from runs.contributions.l12_ust import eligible


class SixSulfateQualification(Component):
    source = (
        "R-HSA-9941305 with PMID 10187838 and PMID 17227754 for UST "
        "acting on GlcA-GalNAc-6-sulfate, and PMID 16192264, already "
        "cited in l12_ust, for the influence of neighbouring GalNAc "
        "sulfation on acceptance. Borrowed: the 1/T unit-input "
        "modification scale of l02_gal3st1 and l12_ust. Assumed: that "
        "qualification is fast and complete, one eligible uronate per "
        "6-sulfated GalNAc, and that no other chain context is required. "
        "The flow moves a chain position between accounting states and "
        "removes no sulfate: the 6-O-sulfate travels with the position "
        "into the eligible pool and onward into the 2-O-sulfated pool "
        "l12_ust owns."
    )
    marked: Stock = reads_amount(U)
    qualified: Stock = reads_amount(U)
    recognition = parameter(1 / T, nonnegative=True)
    qualify = flow(source=marked, target=qualified, rate=recognition * marked,
                   publish_total=True)


# Nothing is declared here. The 6-O-sulfated sites keep their owner
# (l01_chst7, where CHST7 and the CHST3 branch in l05b_chst3 both form
# them) and the eligible uronate pool l12_ust, which holds its own
# allocation rule for the transfer and export that draw on it. This is
# the only component that draws on the 6-O-sulfated pool, so it needs no
# policy of its own.
parts: tuple[Component, ...] = (
    SixSulfateQualification(marked=sulfated, qualified=eligible,
                            ).named("l05b_galnac6s_qualifies_ust_site"),
)
# Supply unmodified GalNAc sites with PAPS and compare the 6-O-
# sulfotransferases present or absent: with them, UST has eligible sites
# and the secreted 2-O-sulfated chondroitin of l12_ust rises at the cost
# of a second PAPS per unit; without them its eligible pool stays empty
# whatever UST itself is set to.
start: dict[Stock, Quantity] = {}
