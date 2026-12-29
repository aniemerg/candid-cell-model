"""R-HSA-6801342. MTHFS on the polyglutamate: 5-formyl-THFPG is spent
into the hexaglutamate methenyl pool the long-tail arm already uses.

l06_mthfs owns MTHFS and runs this cyclization on the monoglutamate,
bundled with the MTHFD1 cyclohydrolase exchange that carries the product
on to 10-formyl-THF and GAR formylation. The long tail has the same
machinery further down: l10_dhf_tail builds THF-Glu6, and
l10b_mthfd1_glu6 owns the hexaglutamate methenyl pool, oxidizes
methylene-THF-Glu6 into it and hands it on through the cyclohydrolase
domain to GART. What was missing is the entry Reactome names here, the
ATP-dependent cyclization of the 5-formyl form on the same long tail.
Only the cyclization is added; the cyclohydrolase on this tail stays
where it is.

What limits the step. Three things, and two of them are shared. The
enzyme is the cohort l06_mthfs owns, read here without being occupied,
so the monoglutamate and hexaglutamate entries add rather than divide it;
that is the approximation to revisit if MTHFS becomes scarce. ATP is the
pool l10_exchange owns under its cytosolic access rule, shared with
every other demand in the cell, and one ATP becomes one ADP and one
phosphate per ring closed, so the step is not free. The substrate is the
third: 5-formyl-THF-Glu6 has no producer in this cell and is supplied as
an input, because the serine hydroxymethyltransferase side reaction that
forms it on the long tail is a separate event; that is stated rather
than hidden, and it is why this module declares that pool and nothing
else.

How that affects the next use of the product. The product is not a new
species here: it joins the hexaglutamate methenyl pool l10b_mthfd1_glu6
owns, under its policy, where the MTHFD1 cyclohydrolase domain hands it
to GART for purine synthesis, in competition with the methylene arm that
feeds the same pool by oxidation, and now with the reduction to
5-methyl-THF-Glu6 that l05b_mthfr_glu6 takes out of that methylene pool.
So mobilizing the stored 5-formyl form adds formyl units for purine
synthesis without passing through the methylene branch point at all,
which is the reason this reaction exists.

Why it matters beyond the accounting, not modeled. 5-formyl-THF and its
polyglutamates inhibit other folate-dependent enzymes, and MTHFS is the
route that clears them; this cell has no inhibition term on those
enzymes, so the clearance appears only as the pool falling. Adding the
inhibition would mean changing rates that other authors own, so it is
left as a note.

Assumed. The rate, borrowed from the monoglutamate cyclization in
l06_mthfs: its 1/(U U T) at unit enzyme, substrate and ATP, with no
preference asserted between chain lengths, although the long tail is
generally the better substrate, so this is conservative. PMID 3801490
and PMID 8522195, the event's references, establish the reaction and its
ATP requirement rather than constants in these units. Water and protons
buffered, as there.

Implemented and parse-checked only. Not exercised in a run.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l06_mthfs import mthfs
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l10b_mthfd1_glu6 import methenyl6
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LongTailCyclization(Component):
    source = (
        "R-HSA-6801342 with PMID 3801490 and PMID 8522195: MTHFS closes "
        "the 5-formyl ring of polyglutamylated folate to "
        "5,10-methenyl-THFPG at the cost of one ATP. Borrowed from "
        "l06_mthfs, the owner of this enzyme: its 1/(U U T) activation "
        "at unit enzyme, substrate and ATP, so both chain lengths run on "
        "one scale, with no preference asserted. Assumed: one ATP to one "
        "ADP and one phosphate per ring, irreversible as written, and an "
        "enzyme read and retained rather than occupied, so no complex is "
        "counted. Water and protons buffered."
    )
    ligase: Stock = reads_amount(U)
    stored: Stock = reads_amount(U)
    methenyl: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    activation = parameter(1 / (U * U * T), nonnegative=True)
    cyclize = cycle(
        rate=activation * ligase * stored * atp,
        per_cycle=[move(1, stored, methenyl), move(1, atp, adp), form(1, phosphate)],
        publish_extent=True,
    )


# Declared and owned here: only the stored hexaglutamate 5-formyl pool,
# which is a scenario input. The enzyme keeps its owner (l06_mthfs, with
# its supply and loss), the hexaglutamate methenyl pool
# l10b_mthfd1_glu6 with its policy, the adenylates l10_exchange and the
# phosphate l10_nak. This is the only component drawing on the pool
# declared here, so it needs no policy of its own.
stored6 = cell.stock(cytosol, "five_formyl_thf_glu6", U)
parts: tuple[Component, ...] = (
    LongTailCyclization(ligase=mthfs, stored=stored6, methenyl=methenyl6,
                        atp=atp_c, adp=adp_c, phosphate=phosphate_c,
                        ).named("l05b_mthfs_glu6_cyclization"),
)
# Supply the stored hexaglutamate and compare MTHFS present or absent:
# formyl units then reach GART in l10b_mthfd1_glu6 without passing the
# methylene branch point, at one ATP each, and the stored pool falls.
# Illustrative, since the rate is borrowed from the monoglutamate
# reaction and the substrate's own source is not modeled.
start: dict[Stock, Quantity] = {stored6: 0 * U}
