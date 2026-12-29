"""P20810 calpastatin (CAST) and P17655 CAPN2. The step behind the
reported negative effect is inhibitor binding: calpastatin binds the
calcium-activated m-calpain and blocks it, so the step that falls is
the talin1 head and rod cut of l09_calpain, and what changes for the
downstream partner is that more intact talin1 is left for the
beta1 integrin engagement of l12_krit1 and for the talin head route.

PMID 18519038 and PMID 25969760 (binding and cell studies of the
calpain-calpastatin pair) with PMIDs 28319173 and 33961781 (later
reports) support calpastatin as the endogenous inhibitor of the
calcium-activated protease. Demonstrated: inhibition of activated
calpain by calpastatin. Assumed: 1:1 binding, both rates, and that the
bound protease does nothing, so inhibition is written as occupancy
rather than as a changed catalytic rate. Calpastatin's own four
inhibitory domains are not resolved; one unit stands for one effective
inhibitory contact.

What this makes explicit. TalinCleavage in l09_calpain says plainly
that calpastatin was folded into its effective activity. This route
puts the inhibitor in the open, drawing on the same active protease
pool. A run that supplies CAST here should therefore read the owner's
1/(U T) cleavage rate as the uninhibited one, or it counts inhibition
twice. Raising that rate to an uninhibited value belongs with its
owner and is not done here.

Only the activated form is bound, following the evidence, so a cell
with low calcium has little bound inhibitor. The resting protease,
its assembly and its idle loss stay with the owner. Optional cohort,
empty by default.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_calpain import active
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CalpastatinBlock(InhibitorBinding):
    source = (
        "PMID 18519038 and 25969760 give the inhibition, no affinity "
        "taken. Assumed 1/(U T) encounter and 2 T residence, the "
        "l12_tgfb1i1 inhibitor scale, against the 1/(U T) cleavage of "
        "l09_calpain, so at unit inputs blocking and cutting are "
        "comparable and the split follows the amounts."
    )


# Owned here: free calpastatin and the inhibited protease. Active
# m-calpain keeps its owner, l09_calpain; it gained a second consumer
# here, so its one policy was added there. The inhibited state has one
# route out, release.
cast = cell.stock(cytosol, "available_calpastatin", U)
held = cell.stock(cytosol, "calpastatin_active_m_calpain", U)
parts: tuple[Component, ...] = (
    CalpastatinBlock(inhibitor=cast, partner=active, bound=held).named("l01_cast_blocks_capn2"),
    Access(pool=cast).named("l01_available_calpastatin_access"),
    synthesis(cast, 0 * U / T, source=(
        "Optional calpastatin pulse, off by default. No Translation makes it "
        "yet. The free amount is unknown and not zero; the hepatocyte "
        "half-lives in the entry are not mapped to T."
    )),
    degradation(cast, 0.1 / T, source=(
        "Borrow the 10 T idle m-calpain lifetime of l09_calpain for the free "
        "inhibitor. Its only loss. Bound calpastatin is protected."
    )),
)
start: dict[Stock, Quantity] = {cast: 0 * U, held: 0 * U}
