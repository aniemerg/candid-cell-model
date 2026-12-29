"""R-HSA-1183003. PPARG occupancy shuts the LEP element, not opens it.

Measured, and the sign is the point. De Vos 1996 (PMID 8770873, J Clin
Invest, rats and rodent adipocytes) found thiazolidinediones repress ob
gene expression through activation of PPARgamma, having set out from
the fact that ob expression rises in obesity and answers to feeding,
insulin and glucocorticoids. So in the white adipocyte programme LEP is
the PPARG target that goes down when the receptor is activated, unlike
ADIPOQ, FABP4, ANGPTL4, CEBPA and the rest of the cohort this cell
already builds from the same PPARG:RXRA:ASCOM element factory. The
event's other references, PMID 8643605 and PMID 12213831, concern the
activating inputs to the ob promoter that are not represented here.

Not measured here: any rate, occupancy or fold, and the mechanism of
the repression, which the paper does not resolve.

How the sign is carried. The ten activating siblings use
l04_acsl1_pparg.ascom_message, where an occupied element templates and
a vacant one does not. That factory cannot express repression, so this
file keeps only its element binding, the same DR1 entry and escape the
whole cohort uses, and inverts the output: the vacant LEP element
templates at the shared completion weight and a PPARG:RXRA-occupied
element templates nothing. A thiazolidinedione-like rise in the pair
therefore takes template away. The basal drive is left implicit in the
vacant state rather than given a factor of its own, which is what the
unrepresented activating inputs would replace.

What it reaches. The message is translated on the shared ribosomes and
the completed chain is released into the external leptin pool that
l01_bbs_lepr declares, where one available surface LEPRb captures it.
That receptor arrives through the BBSome and exocyst route of the same
module, so this change gives that route its ligand from inside the cell
for the first time instead of requiring a supplied pulse. Upstream, the
PPARG:RXRA pair this element takes is the one the ten activating
elements draw on, so occupying the LEP element also costs them, and the
message competes for ribosomes.

Borrowed. The l04_acsl1_pparg PairedSite, 1/(U T) entry and 0.5/T
escape at a DR1 element, and its 0.001 U template scale. The l04_mnt
completion share and background denominator, and the shared message
decay. The 0.5/T lumped release that l07_adipoq_pparg uses for
adiponectin, which absorbs signal peptide cleavage, ER folding, Golgi
transit and exocytosis and counts one completed chain as one
binding-competent extracellular unit; leptin is a small secreted
helical cytokine, so the same lump applies without a separate ER route.

Assumed. One pair per element and complete loss of output while
occupied, an upper bound on a repression measured as reduced mRNA. The
basal weight equals the activating cohort's per-element weight, which
nothing settles. No loss is given to extracellular leptin, so it
accumulates until captured, as the other extracellular ligands in this
cell do. The rodent context of the measurement is not imposed, and the
insulin and glucocorticoid inputs the paper names are unknown here, not
zero.

Conditional on an adipocyte-like cohort: the element is supplied at the
cohort scale, and the PPARG:RXRA pair starts where its own module puts
it, so by default the element is vacant and templates, and activating
the receptor is what turns it down. Compare LEP message, new leptin,
external leptin and occupied LEPRb across the PPARG:RXRA pair, and
watch the ADIPOQ and FABP4 elements for the pair this one takes. Count
one pair and one element per occupied state, and one chain per released
unit. Implemented and parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs import accessibility as ac
from runs.contributions import l04_acsl1_pparg as ascom, transcription as tx, translation as tr
from runs.contributions.l01_bbs_lepr import leptin
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_pparg_rxra import dimer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class LepElement(ascom.PairedSite):
    source = (
        "R-HSA-1183003, PMID 8770873: PPARgamma activation represses ob gene "
        "expression. One PPARG:RXRA pair per element, with the DR1 entry and "
        "escape the activating cohort uses, so the two differ only in output."
    )


class LepBasalOutput(MNTTemplate):
    source = (
        "PMID 8770873, direction only. The vacant element templates and the "
        "occupied one does not, which is how the measured repression is "
        "carried. Borrow the l04_mnt completion share per element."
    )


class LeptinRelease(Component):
    source = (
        "Borrow the 0.5/T lumped release l07_adipoq_pparg uses for "
        "adiponectin: signal peptide cleavage, ER folding, Golgi transit and "
        "exocytosis absorbed into one 2 T interval, counting one completed "
        "chain as one binding-competent extracellular unit."
    )
    precursor: Stock = reads_amount(U)
    secreted: Stock = reads_amount(U)
    delivery = parameter(0.5 / T, nonnegative=True)
    release = flow(source=precursor, target=secreted,
                   rate=delivery * precursor, publish_total=True)


site, occupied = nuclear = tuple(cell.stock(nucleus, key, U) for key in (
    "lep_pparg_element", "lep_pparg2_rxra",
))
message, inactive, engaged, precursor = cytosolic = tuple(cell.stock(cytosol, key, U) for key in (
    "lep_mrna", "lep_inactive_mrna", "lep_ribosomes", "new_leptin",
))
# The PPARG:RXRA pair keeps its one policy with the activating cohort and
# ribosomes theirs in translation. External leptin keeps its declaration,
# start and capture in l01_bbs_lepr; this file only adds a source for it.
# Each stock declared here is drawn by a single component: the element by
# the pair binding, the occupied state by its escape, the message by its
# decay and the chain by its release.
parts: tuple[Component, ...] = (
    LepElement(inhibitor=dimer, partner=site, bound=occupied).named("l07b_lep_pparg_site"),
    LepBasalOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                   available=site, message=message).named("l07b_lep_basal_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l07b_lep_message_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged,
                   product=precursor).named("l07b_translate_lep"),
    LeptinRelease(precursor=precursor, secreted=leptin).named("l07b_leptin_release"),
)
# The cohort template scale the activating elements use, vacant to begin with.
start: dict[Stock, Quantity] = {
    site: 0.001 * U,
    **{s: 0 * U for s in (occupied, *cytosolic)},
}
