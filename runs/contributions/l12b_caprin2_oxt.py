"""Which step makes CAPRIN2 positive for oxytocin: it holds the tail on.

Q6IMN6 (CAPRIN2) with P01178 (OXT). PMID 35051932 (Bárez-López et al.
2022, Neuroendocrinology 112:1058-1077; rat supraoptic and
paraventricular magnocellular neurons under normal, dehydrated and
rehydrated conditions, with RNA immunoprecipitation, Northern blots of
poly(A) tails and luciferase assays) reports that CAPRIN2 is expressed
in oxytocin and vasopressin neurons, that its message and protein rise
with dehydration, that CAPRIN2 binds Oxt mRNA and regulates its
poly(A) tail length, and that its own message is retained in the
nucleus during dehydration, which may limit how much reaches the
cytoplasm. CREB3L1 is the transcriptional half of the same paper and
is not touched here.

So the step is post-transcriptional and sits on the tail. The cell
models message decay as deadenylation that switches off initiation,
followed by clearance, so poly(A) tail length is exactly the quantity
this record speaks to, and a bound protein that keeps the tail long is
expressed as a message that stays initiation-competent. The sign comes
from the signed relationship and from the tail being the thing kept,
not from a measured magnitude: the record states regulation of tail
length without a number or a direction, so protection is a reading,
flagged as one, and reversing it means letting the bound form decay
and protecting the free one instead.

The gap this fills. l12_oxt_processing builds the prohormone cut, the
amidation and the packaging that make granule oxytocin, and l05_oxt
takes the loaded granule through exocytosis to the receptor and
LNPEP. But the prohormone itself had only a zero-rate placeholder
supply, and that file says so: no Translation in the cell makes it. So
oxytocin existed only as a pulse someone set by hand. This module
supplies the message, its decay, its translation into that prohormone,
and the CAPRIN2 contact that governs the first of those. The
placeholder is removed in its own file, leaving one owner for
precursor production.

What another component sees. More protected message means more
prohormone, so more extended hormone after the PC2 cut, more amidated
hormone after PAM, more loaded granules, and through l05_oxt more
external oxytocin for OXTR occupancy and for LNPEP cleavage. Each
CAPRIN2 taken onto the message is one fewer chain for the trimer and
the WNT3A:FZD:LRP6 docking of l06_caprin2, so the oxytocin route and
that Wnt route compete for one pool, which is the comparison this
change makes available. Translation of both message forms draws on the
shared free ribosome pool of runs.contributions.translation against
the ACTB, ALDH2 and the other messages, and cleared message leaves as
rna_fragments through that module's own clearance.

Both forms translate. A long poly(A) tail supports initiation rather
than blocking it, so the CAPRIN2-bound message is translated as well as
protected, through a second instance of the same Translation step with
its own engaged-ribosome pool. Giving the bound form no output would
make protection indistinguishable from sequestration, which is not what
the record describes.

What is not claimed. No tail length is counted: the two states stand
for long and short, and no number of adenosines is represented. The
dehydration context is the input a run supplies by raising CAPRIN2; the
nuclear retention of the Caprin2 message itself is a separate
regulation of the regulator, with no counterpart here, and is left
out. CREB3L1 and the vasopressin message are outside this change. The
rat measurements are not converted.

Units and provenance. Measured: the CAPRIN2 contact with Oxt mRNA and
its effect on poly(A) tail length, the rise with dehydration, and the
nuclear retention (PMID 35051932). Borrowed: the 0.25/T deadenylation
and 0.5/T clearance of runs.contributions.translation MessageDecay and
its 1/(U T) ribosome loading and 1/T completion, both reused by
instantiation; 1/(U T) association and 0.5/T release, a 2 T dwell, the
cell's standard two-body scale, for the contact; two uses per T for a
shared pool from l09_turnover, including the policy this change adds to
the CAPRIN2 chain in l06_caprin2. Assumed: one CAPRIN2 per message, the
protective direction, and that translation delivers straight into the
granule prohormone pool, lumping synthesis, targeting and packaging,
which is what the placeholder it replaces already assumed.

Illustrative comparison, not a prediction. Induce the OXT message, then
give CAPRIN2 at 0, 0.5 and 1 U and compare free and bound message,
prohormone, amidated hormone, loaded granules and external oxytocin;
the raised case stands for dehydration. Then halve the free ribosome
pool to see the competition, and set the protection aside by letting
both forms decay alike. Implemented and parse-checked only; not
exercised in any run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l06_caprin2 import chain as caprin2
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_oxt_processing import precursor
from runs.contributions.translation import MessageDecay, Translation, free as ribosomes
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis


class TailContact(Component):
    source = (
        "PMID 35051932 shows CAPRIN2 bound to Oxt mRNA and changing its "
        "poly(A) tail length, with no affinity, stoichiometry, rate or "
        "direction. Assume one CAPRIN2 per message and borrow the "
        "cell's standard 1/(U T) association with a 2 T dwell. The "
        "bound message is left out of the decay route, which is where "
        "the protection lives and the only place the sign appears; it "
        "is still translated, because a long tail supports initiation. "
        "CAPRIN2 is returned whole on release."
    )
    protein: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=association * protein * message,
                 per_cycle=[spend(1, protein), spend(1, message), form(1, bound)],
                 publish_extent=True)
    leave = cycle(rate=off * bound,
                  per_cycle=[spend(1, bound), form(1, protein), form(1, message)])


message, bound, inactive, engaged, held = states = tuple(cell.stock(cytosol, key, U) for key in (
    "oxt_mrna", "caprin2_oxt_mrna", "oxt_inactive_mrna", "oxt_ribosomes",
    "caprin2_oxt_ribosomes",
))
parts: tuple[Component, ...] = (
    # The free message is claimed by the CAPRIN2 contact and by deadenylation,
    # so it takes the one policy of this file. The CAPRIN2 chain keeps the
    # policy this change adds to l06_caprin2, the free ribosome pool the one
    # runs.contributions.translation holds, and the prohormone its owner's;
    # none gets a second one here. The bound message and the two engaged
    # pools have one claim apiece.
    Access(pool=message).named("l12b_oxt_message_access"),
    TailContact(protein=caprin2, message=message, bound=bound).named("l12b_caprin2_oxt_tail"),
    MessageDecay(message=message, inactive=inactive).named("l12b_oxt_decay"),
    Translation(message=message, free=ribosomes, engaged=engaged,
                product=precursor).named("l12b_translate_oxt"),
    Translation(message=bound, free=ribosomes, engaged=held,
                product=precursor).named("l12b_translate_oxt_protected"),
    synthesis(message, 0 * U / T,
              source="Optional induction of the OXT message; zero unless a run supplies it. "
                     "CREB3L1, the transcriptional half of the same record, is not modeled, so "
                     "no transcription rate is claimed."),
)
# Count one message across the free, CAPRIN2-bound and inactive cohorts, with
# the cleared fraction leaving as rna_fragments; one CAPRIN2 in each bound
# message alongside its chain, trimer and docked states; one ribosome in each
# engaged unit until completion; and one prohormone per completion, counted on
# into the extended, amidated, packaged and secreted forms.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
