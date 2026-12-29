"""The NPM1:AP-2alpha corepressor silences HSPD1, the source of HSP60 rings.

Reactome R-HSA-8869558 (release 99): HSPD1 gene expression is
repressed by the complex of NPM1 and the TFAP2A homodimer. Liu et
al. 2007 (EMBO Rep 8:394, PMID 17318229), retinoic acid induced
differentiation: nucleophosmin acts as a novel AP2alpha-binding
transcriptional corepressor, the complex is recruited to retinoic
acid responsive promoters through the AP-2alpha consensus sequence,
and it engages histone deacetylases there; knocking nucleophosmin
down relieves the repression. The abstract gives no occupancy, fold
change or rate.

The target this complex was waiting for. l07_npm1_tfap2a builds the
NPM1:AP-2alpha dimer complex and says in as many words that
recruitment to a repressed promoter was not built because the cell
had no target for it. HSPD1 is that target here, and it is one worth
having: the heptameric HSP60 ring of l02_hspe1 has a sharing policy
and no source at all, so the chaperonin that folds imported OTC, and
that l03_kmea methacrylates, exists only as a closed pulse.

Reused stocks. The repressor is the complex of l07_npm1_tfap2a, made
from shuttling NPM1 and the AP-2alpha homodimer, both optional. The
product is the matrix HSP60 ring of l02_hspe1. Both keep their one
sharing policy with their owners, except the complex, which gains a
second draw here and so takes its policy in its own owner's file.

Model. Supply 0.001 U of HSPD1 promoter equivalents, the background
locus weight. The vacant promoter is the productive state, taking
the l04_mnt completion share, and one NPM1:AP-2alpha complex
silences it; both return on release. The message decays through the
shared route and is translated on shared ribosomes into a cytosolic
precursor. Seven precursors then give one matrix ring, the
heptameric unit l02_hspe1 counts.

What changes. HSP60 supply now follows AP-2alpha and NPM1 together:
either partner alone leaves the promoter vacant and productive, and
only the complex represses, which is the measured corepressor
arrangement. More rings mean more OTC folded, so more citrulline,
and more free ring for lysine methacrylation; fewer rings leave
imported OTC chains unfolded in the matrix. Each silenced promoter
is one complex withheld from its own dissociation, and so indirectly
one dimer kept from returning to the CDH1, TGFA, ESR1 and CGA
elements. Sum vacant and silenced for the promoter.

Assumed. One complex per promoter with the 1/(U T) encounter and 2 T
residence of the other AP-2alpha contacts, and the HSPD1 promoter
treated as one of the AP-2alpha consensus elements the paper
describes, which it does not name. Seven chains per ring is the
heptamer of l02_hspe1. Mitochondrial targeting, the TOM and PAM
motors, the processing peptidase and the ATP those steps use are all
absorbed into one assembly step, and no cytosolic loss is given to
the precursor: this is a lower bound on the cost of a ring, and it
means the route cannot compete for the PAM motor that OTC import
uses. The deacetylase engagement the paper reports is inside the
silencing, not written as a mark. Retinoic acid is not represented,
so no ligand gate is applied, as in l07_npm1_tfap2a. Implemented
without a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l02_hspe1 import ring
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_npm1_tfap2a import held as corepressor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class HspdSilencing(PromoterBinding):
    source = (
        "R-HSA-8869558; PMID 17318229: the NPM1:AP-2alpha complex is "
        "recruited through AP-2alpha elements and represses there. One "
        "complex per promoter. Borrow the open-dependent 1/(U T) "
        "encounter and 2 T residence of the other AP-2alpha contacts."
    )


class HspdOutput(MNTTemplate):
    source = (
        "PMID 17318229, direction only: knocking nucleophosmin down "
        "relieves the repression. The vacant promoter takes the l04_mnt "
        "completion share and the silenced one writes nothing, an upper "
        "bound on the measured relief."
    )


class RingAssembly(Component):
    source = (
        "l02_hspe1 counts one heptameric HSPD1 ring, so seven chains "
        "give one ring. Assume 1/T assembly at unit precursor, with "
        "mitochondrial targeting, the TOM and PAM motors, processing "
        "and their ATP absorbed. No rate is measured and no motor is "
        "debited."
    )
    precursor: Stock = reads_amount(U)
    ring: Stock = reads_amount(U)
    assembly = parameter(1 / T, nonnegative=True)
    assemble = cycle(rate=assembly * precursor,
                     per_cycle=[spend(7, precursor), form(1, ring)], publish_extent=True)


vacant, silenced = nuclear_states = tuple(cell.stock(nucleus, key, U) for key in (
    "hspd1_promoter", "hspd1_promoter_tfap2a_npm1",
))
message, inactive, engaged, precursor = cytosolic_states = tuple(
    cell.stock(cytosol, key, U) for key in (
        "hspd1_mrna", "hspd1_inactive_mrna", "hspd1_ribosomes", "cytosolic_hspd1_chain",
    ))
# The corepressor complex gains a second draw here, so its one policy
# is added in its owner's file, l07_npm1_tfap2a. The matrix ring keeps
# its own in l02_hspe1 and this module only adds to it. Every stock
# declared here is drawn by one component: assembly alone draws the
# precursor, since translation only forms it.
parts: tuple[Component, ...] = (
    HspdSilencing(free=corepressor, vacant=vacant, bound=silenced, opened=ac.opened,
                  closed=ac.closed).named("l04_hspd1_npm1_silencing"),
    HspdOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
               available=vacant, message=message).named("l04_hspd1_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l04_hspd1_message_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged,
                   product=precursor).named("l04_translate_hspd1"),
    RingAssembly(precursor=precursor, ring=ring).named("l04_hspd1_ring_assembly"),
)
start: dict[Stock, Quantity] = {
    vacant: 0.001 * U, silenced: 0 * U, **{s: 0 * U for s in cytosolic_states},
}
