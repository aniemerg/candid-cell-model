"""Does ADAR3 on the DUSP1 3' UTR lengthen the message, and who notices?

Q9NS39 (ADARB2, ADAR3) with P28562 (DUSP1). PMID 10836796 (Chen et al.
2000, RNA) described ADAR3 as a third ADAR family member with both
single- and double-stranded RNA binding domains and no detectable
deaminase activity. PMID 31552420 (Wang et al. 2019, Nucleic Acids Res)
engineered a catalytically active ADAR3 pentamutant, used it to recover
wild-type ADAR3 binding sites in glioblastoma cells, found the 3' UTRs
of the EGR1 and DUSP1 messages among them, and reported that wild-type
ADAR3 can regulate transcript levels of both. PMID 35850307 (Raghava
Kurup et al. 2022, J Biol Chem) adds that ADAR3 binds thousands of
transcripts, that its binding tracks reduced editing, and that it can
raise a protein without changing its message, so its effects are
post-transcriptional and need not run through editing.

So the engagement is with the message, not the phosphatase. The two
reported locations are both nuclear and the partner is the DUSP1
transcript, which is where a nuclear, catalytically dead,
3'-UTR-binding protein can act. No deamination of this transcript is
modeled: ADAR3 has no activity to do it with.

Direction, and what is assumed. The record says ADAR3 regulates DUSP1
transcript levels without saying which way. Protection is the sign
chosen here, for two reasons stated as reasons and not as evidence:
the site is the 3' UTR, and the only message decay the cell models is
deadenylation-driven, which a 3'-UTR-bound protein would occlude. The
sign is one choice in one place, the bound state's exclusion from the
decay route, and flipping it means letting the bound state decay and
protecting the free one instead. If the paper's direction turns out to
be the opposite, that is the edit.

What another component sees. The product of the message is the active
DUSP1 of l12_dusp1, so ADAR3 reaches straight into the nuclear ERK2
reset: more protected message means more DUSP1, faster return of
doubly phosphorylated ERK2 to its unphosphorylated form, and less
nuclear active ERK2 for everything that reads it, including the DUSP1
stabilization loop in that same module, which phosphorylates DUSP1 on
Ser359 and Ser364 and doubles its lifetime. The two run in the same
direction, so ADAR3 supply compounds. Translation also competes for
the shared free ribosome pool of runs.contributions.translation
against the ACTB and ALDH2 messages, and each decayed message leaves
as rna_fragments through that module's own clearance.

Ownership moved deliberately. l12_dusp1 carried a zero-rate
synthesis of active DUSP1 as a placeholder for induced enzyme. A
Translation now makes the protein, so that placeholder is removed in
its file, leaving one owner for DUSP1 production. l12_dusp1 keeps both
of its degradation terms, for the plain and the stabilized form, and
this file adds none.

Simplifications named. Export is a lumped first-order step rather than
the TAP-receptor route l04_adar2 uses for its own transcript, because
the record says nothing about how this message leaves the nucleus and
because a lumped step adds no third claim on the shared receptor.
Transcription is an optional supply at zero, as everywhere else in the
cell, so a run decides whether DUSP1 is induced at all; the record's
immediate-early character of the gene is the reason a run would.
Translation delivers the protein straight into the nuclear active pool,
lumping cytoplasmic synthesis, folding, any activation and nuclear
import into one completion. That follows the convention of
runs.contributions.translation, which releases its own products
directly into a monomer and a pre-import pool, and it is what the
zero-rate placeholder it replaces already assumed.

Units and provenance. Measured: the absence of ADAR3 deaminase
activity and its two RNA binding domains (PMID 10836796); the DUSP1
3' UTR as an ADAR3 site and the regulation of its transcript level
(PMID 31552420); the post-transcriptional, non-editing route
(PMID 35850307). Borrowed: the 0.25/T deadenylation and 0.5/T
clearance of runs.contributions.translation MessageDecay, reused by
instantiation in both compartments; its 1/(U T) ribosome loading and
1/T completion, reused as Translation; 1/(U T) association and 0.5/T
release, a 2 T dwell, from the l04_adar2 transcript contact; two uses
per T for a shared pool from l09_turnover; the 10 T free lifetime
l04_adar2 gives its own ADAR monomer. Assumed: one ADAR3 per message,
a 1 T lumped export, and that the bound message is exported only after
release. No affinity, copy number, half-life or editing rate is taken
from any source, and no glioblastoma measurement is converted to U.

Illustrative comparison, not a prediction. Induce the DUSP1 message,
then give ADAR3 at 0, 0.5 and 1 U and compare nuclear message,
cytosolic message, active DUSP1, stabilized DUSP1 and nuclear doubly
phosphorylated ERK2 under the same MEK drive. Repeat with the free
ribosome pool halved to see the competition. Implemented and
parse-checked only; not exercised in any run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_dusp1 import enzyme as dusp1
from runs.contributions.translation import MessageDecay, Translation, free as ribosomes
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class UtrBinding(Component):
    source = (
        "PMID 31552420 places wild-type ADAR3 on the DUSP1 3' UTR and "
        "reports regulation of transcript level, with no affinity, "
        "stoichiometry or direction. Assume one ADAR3 per message and "
        "borrow the 1/(U T) association and 0.5/T release of the "
        "l04_adar2 transcript contact. The bound message is left out "
        "of the decay route, which is where the protection lives, and "
        "it must release ADAR3 before export. ADAR3 is returned whole; "
        "no deamination is modeled, because PMID 10836796 reports none."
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


class MessageExport(Component):
    source = (
        "Lump nuclear export into one 1 T step, the same transit the "
        "l04_adar2 TAP release uses, without claiming a receptor for "
        "this message. Only unbound message is exported."
    )
    nuclear: Stock = reads_amount(U)
    cytosolic: Stock = reads_amount(U)
    transit = parameter(1 / T, nonnegative=True)
    export = flow(source=nuclear, target=cytosolic, rate=transit * nuclear, publish_total=True)


adar3 = cell.stock(nucleus, "nuclear_adarb2", U)
nuclear_message = cell.stock(nucleus, "dusp1_mrna_nuclear", U)
bound = cell.stock(nucleus, "adarb2_dusp1_three_utr", U)
nuclear_inactive = cell.stock(nucleus, "dusp1_inactive_mrna_nuclear", U)
message = cell.stock(cytosol, "dusp1_mrna", U)
inactive = cell.stock(cytosol, "dusp1_inactive_mrna", U)
engaged = cell.stock(cytosol, "dusp1_ribosomes", U)
states = (adar3, nuclear_message, bound, nuclear_inactive, message, inactive, engaged)
parts: tuple[Component, ...] = (
    # The nuclear message is claimed by ADAR3 binding, by export and by
    # deadenylation, and ADAR3 by binding and by its own loss, so each takes
    # the one policy of this file. The free ribosome pool keeps the single
    # policy that runs.contributions.translation holds over it, and none is
    # added here. The remaining pools have one claim apiece.
    Access(pool=nuclear_message).named("l12b_dusp1_nuclear_message_access"),
    Access(pool=adar3).named("l12b_nuclear_adarb2_access"),
    UtrBinding(protein=adar3, message=nuclear_message, bound=bound).named("l12b_adarb2_dusp1_utr"),
    MessageDecay(message=nuclear_message,
                 inactive=nuclear_inactive).named("l12b_dusp1_nuclear_decay"),
    MessageExport(nuclear=nuclear_message, cytosolic=message).named("l12b_dusp1_message_export"),
    MessageDecay(message=message, inactive=inactive).named("l12b_dusp1_cytosolic_decay"),
    Translation(message=message, free=ribosomes, engaged=engaged,
                product=dusp1).named("l12b_translate_dusp1"),
    synthesis(nuclear_message, 0 * U / T,
              source="Optional induction of this immediate-early message; zero unless a run "
                     "supplies it. No transcription rate is claimed."),
    degradation(adar3, 0.1 / T,
                source="No measured ADAR3 half-life. Borrow the 10 T free monomer lifetime "
                       "l04_adar2 assumes for its own ADAR subunit. Bound ADAR3 is not retired."),
)
# Count one DUSP1 message across nuclear, ADAR3-bound, exported and both
# inactive cohorts, with the cleared fraction leaving as rna_fragments
# through the shared clearance; one ADAR3 in each bound state; and one
# ribosome in each engaged unit until completion.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
