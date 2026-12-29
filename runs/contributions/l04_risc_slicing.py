"""Guide-loaded AGO2 cuts an exactly matched message and is released.

Reactome R-HSA-426520 (release 99, cytosol): endonucleolytic RISC
hydrolyzes target RNAs that match the guide exactly, leaving a 5'
phosphate and a 3' hydroxyl. Liu et al. 2004 (Science 305:1437,
PMID 15284456): Argonaute2 is the catalytic component. Baillat and
Shiekhattar 2009 (Mol Cell Biol 29:4144, PMID 19470757): TNRC6
family proteins act with AGO2. Ameres et al. 2007 (Cell 130:101,
PMID 17632058) and Landthaler et al. 2008 (RNA 14:2580, PMID
18978028) are cited by the event. Titles only for these four.
Natural case: Yekta et al. 2004 (Science 304:594, PMID 15105502),
miR-196 has extensive complementarity to HOXB8 mRNA, and fragments
diagnostic of miR-196-directed cleavage were found in mouse
embryos. Transferred to the conserved human pair. No rate, site
count or abundance is taken.

Already present. Free AGO2, shared by every guide in the cell
(l05_ago2), TNRC6C, and the load, capture and release steps used
for held, uncut targets (l06_mir132). SMG6 cleavage products go to
the DIS3L exosome and XRN1 (l04_smg6, l04_dis3l, l04_dcp2). No
guide-directed cut existed.

Model, for an optional cohort of HOXB8 message and miR-196. AGO2
loads the guide. Loaded AGO2 with one TNRC6C captures one message.
The held message is cut once. The cut returns the loaded AGO2 and
TNRC6C, so one guide can act again, and gives one capped upstream
piece and one downstream piece with a 5' phosphate. These join the
fragment pools that the exosome and XRN1 already clear.

What limits. Loaded AGO2 limits the cut: every other guide draws
the same free AGO2, and TNRC6C is shared with the holding routes.
Because the catalyst returns at each cut, a small loaded pool can
clear a larger message cohort, unlike the one-to-one holds. The
products add to the load on XRN1 and the exosome, so clearance of
SMG6 pieces slows when both arrive together. Count message as free,
held, cut pieces and basal inactive forms.

Assumed. The cut has a 1/T hazard on the held message, as for SMG6,
against 1/T release uncut. HOXB8 message is a supplied cohort with
basal decay. It has no template or translation here because HOXB8
protein has no consumer in this cell. MOV10 is permissive and
implicit. Fragment counts in the SMG6-named pools then include
these pieces. No tested behavior is claimed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l05_ago2 as ago, l06_mir132 as risc, translation as tr
from runs.contributions.l04_dcp2 import smg6_body as downstream
from runs.contributions.l04_smg6 import upstream
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MatchedCapture(risc.Mecp2Target):
    source = (
        "PMID 15105502 for the pair. Borrow the l06_mir132 steps: AGO2 "
        "loading and 0.25/T guide loss from l05_ago2, 1/(U² T) capture "
        "with TNRC6C and 1/T release of the uncut message."
    )


class GuidedCut(Component):
    source = (
        "R-HSA-426520, PMID 15284456. AGO2 is the retained catalyst and "
        "returns loaded with its TNRC6C. One cut gives one upstream and "
        "one downstream piece. Assume a 1/T hazard on the held message, "
        "the l04_smg6 cleavage scale. Water is implicit. No ATP is spent."
    )
    held: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    effector: Stock = reads_amount(U)
    upstream: Stock = reads_amount(U)
    downstream: Stock = reads_amount(U)
    cleavage = parameter(1 / T, nonnegative=True)
    cut = cycle(
        rate=cleavage * held,
        per_cycle=[spend(1, held), form(1, loaded), form(1, effector),
                   form(1, upstream), form(1, downstream)],
        publish_extent=True,
    )


guide, loaded, message, held, inactive = states = tuple(cell.stock(cytosol, key, U) for key in (
    "mir196", "ago2_mir196", "hoxb8_message", "hoxb8_mir196_ago2_tnrc6c", "hoxb8_inactive_message",
))
parts: tuple[Component, ...] = (
    MatchedCapture(guide=guide, ago2=ago.ago2, loaded=loaded, effector=risc.effector,
                   message=message, bound=held).named("l04_hoxb8_mir196_capture"),
    GuidedCut(held=held, loaded=loaded, effector=risc.effector, upstream=upstream,
              downstream=downstream).named("l04_hoxb8_mir196_cut"),
    tr.MessageDecay(message=message, inactive=inactive).named("l04_hoxb8_message_decay"),
    # Guide loss and capture draw loaded AGO2. Capture and basal decay
    # draw the message. Release and the cut draw the held message.
    # Free AGO2 and TNRC6C keep their policies in l05_ago2 and l06_mir34bc.
    # AGO2 loading here and AGO3 loading in l04_ago3_exact both draw the guide.
    Access(pool=guide).named("l04_mir196_guide_access"),
    Access(pool=loaded).named("l04_mir196_loaded_access"),
    Access(pool=message).named("l04_hoxb8_message_access"),
    Access(pool=held).named("l04_hoxb8_held_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
