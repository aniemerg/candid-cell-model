"""P17752. The peripheral TPH isoform on the pools TPH2 already uses.

R-HSA-209828 lists TPH1 and TPH2 for tryptophan hydroxylation. Only
TPH2 is in this cell (l10_tph2), so this adds the other molecular form
rather than the same reaction twice, and the two differ in measured ways
that the shared pools feel.

Measured isoform difference. Windahl, Boesen, Karlsen and Christensen
2009, Protein J 28(9-10):400-6, doi:10.1007/s10930-009-9207-y,
PMID 19816759, expressed and purified the catalytic domains of human
TPH1 and TPH2 and compared them: substrate inhibition by tryptophan
occurs with isoform 1 and not with isoform 2, and the Km for
tetrahydrobiopterin is more than ten times larger for isoform 1. Both
findings are from one study on the two human catalytic domains, so they
are measured as a comparison; the catalytic domain lacks the regulatory
domain, which is a caveat on transferring them to the full enzymes.

Values. The pterin midpoint here is 10 U against the 1 U l10_tph2
assumes, the lower bound of the reported ratio and so a conservative
reading, on that module's assumed BH4 scale rather than a measured
concentration. The tryptophan midpoint of 0.413 U is borrowed from
l10_tph2 unchanged, because the study reports no separate Km for
tryptophan here. The 5 U substrate inhibition constant is assumed, at
500 micromolar on the 100 micromolar per U mapping l10_tph2 uses for
this substrate; only the existence of the inhibition is measured, and
the constant is the replaceable part. Oxygen midpoint, coupling and
1/T turnover are borrowed from l10_tph2 so that the two isoforms differ
only where the evidence says they differ.

What another component sees. TPH1 draws on the same cytosolic
tryptophan l06_wars1 owns, under the one access policy l10_tph2 placed
there, and competes with WARS1 charging for it. Because its pterin
midpoint is tenfold higher, TPH1 is the isoform that reports the state
of the BH4 pool l05_spr owns: at low BH4 it is nearly silent while TPH2
still turns over, and what it does use leaves 4a-carbinolamine, so TH,
PAH, NOS3 and the radical rescue in l06_bh4_ascorbate feel it through
the same cofactor. Its 5-hydroxytryptophan joins the pool l09_ddc
decarboxylates, and the serotonin that follows is what MAOA oxidizes in
l10_maoa. The substrate inhibition is the context-specific part: a
tryptophan load that speeds TPH2 slows TPH1, so the two isoforms move
apart exactly when tryptophan rises.

Conditional cohort, as in l10_tph2: the active amount starts at 0 U and
has no effective synthesis, because this cell is not assigned to an
enterochromaffin, pineal or platelet lineage. That is an unspecified
cohort, not a claim that TPH1 is absent. Implemented and parsed only,
not exercised.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l05_spr import bh4, carbinolamine
from runs.contributions.l06_wars1 import trp
from runs.contributions.l09_ddc import htp
from runs.contributions.l10_maoa import oxygen
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Tph1Hydroxylation(Component):
    source = (
        "PMID 19816759 human TPH1 against TPH2 catalytic domains: "
        "tryptophan substrate inhibition present in isoform 1 only and "
        "a pterin Km over tenfold larger. Count iron-loaded active TPH1, "
        "assume independent occupancy of pterin and oxygen as l10_tph2 "
        "does, complete coupling, and no pterin recycling in the pulse. "
        "The inhibition constant is assumed and replaceable."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidant: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(0.413 * U, within=(0.001, 1000))
    pterin_half = parameter(10 * U, within=(0.001, 1000))
    inhibition = parameter(5 * U, within=(0.001, 1000))
    # Each denominator carries a positive constant, so no term divides by
    # a pool that can empty.
    hydroxylate = cycle(
        rate=turnover * enzyme
        * substrate / (half + substrate + substrate * substrate / inhibition)
        * reduced / (pterin_half + reduced) * oxidant / (1 * U + oxidant),
        per_cycle=[move(1, substrate, product), move(1, reduced, spent), spend(1, oxidant)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_tph1", U)
reaction = Tph1Hydroxylation(
    enzyme=active, substrate=trp, reduced=bh4, oxidant=oxygen, product=htp, spent=carbinolamine,
).named("l10_tph1_hydroxylation")
parts: tuple[Component, ...] = (
    reaction,
    # No access policy here: l10_tph2 owns the cytosolic tryptophan policy
    # and l05_spr owns BH4 with the single policy l06_bh4_ascorbate notes.
    synthesis(active, 0 * U / T, source="Optional peripheral TPH1 cohort, as for TPH2."),
    degradation(active, 0.1 / T, source="Borrow the 10 T active lifetime l10_tph2 took from PAH."),
)
# At fixed TPH2 vary TPH1 and BH4 and compare DDC substrate supply with
# the carbinolamine left for PCBD1, then repeat across a tryptophan load
# to separate the two isoforms by substrate inhibition.
start: dict[Stock, Quantity] = {active: 0 * U}
