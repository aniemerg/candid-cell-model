"""Build the ID1 gene from p-S133 CREB1 with LYL1 and EP300, so the ID1
protein that sequesters E47 and the clock proteins finally has a source.

Reactome R-HSA-9613451 "p-S133 CREB1, LYL1 and EP300 bind the ID1 and ID3
genes" (human release 99, in R-HSA-9031628 NGF-stimulated transcription),
whose complex members include LYL1 (P12980).

Measured context. PMID 15620361 (Impey et al., Cell 2004) is the CREB1
evidence: a genome-wide analysis of CREB regulatory regions that defines
the regulon this gene belongs to. PMID 18160048 (San-Marina et al.,
Biochim Biophys Acta 2008) is the LYL1 evidence and is direct: LYL1
interacts with CREB1 and alters the expression of CREB1 target genes.
PMID 11840323 (Rivera and Murre, Oncogene 2001) reviews what the Id
proteins do, and PMID 27128622 (Zhao et al., PLoS One 2016) shows the
combined Id1 and Id3 deletion phenotype, which is why the two genes are
annotated in one event. EP300 is in the complex on Reactome's annotation
and is consistent with the S133-dependent coactivator recruitment this
cell already models in l06_creb1, but none of these papers measures it at
this element, which is recorded here rather than dressed up. None reports
an occupancy, an affinity, a rate or an order of assembly, so the contact
scales are borrowed and the assembly order is assumed.

What the output feeds. This cell already uses ID1 protein in three
places: l07_e47 captures the E47 bHLH monomer with it, and l07_id1 pairs
it with CLOCK and with BMAL1, taking both out of circadian pairing. That
pool had no maker and no loss, so every one of those effects ran off an
empty or supplied stock. This arm makes it: the assembled element
templates the ID1 message, which is translated on the shared ribosomes
into the same nuclear ID1 pool, and because the pool now has a source it
also gets its first loss, the step l04_gfap_erbb4 took for GFAP. More
CREB1 phosphorylation therefore means more ID1, less free E47 and less
free CLOCK and BMAL1.

Which free partner becomes limiting. Three of them, and each is shared.
p-S133 CREB1 is made by RSK in l06_creb1 and taken by CREBBP there and by
the MITF-M promoter in l05_creb_mitf, so an element loaded here is CREB1
unavailable to those. Free EP300 is the nuclear pool of l07_auts2, shared
with the AUTS2 complex, the RUNX1 and ESR1 contacts and the other
coactivator steps. LYL1 is the one nothing owned, so it is declared here
with one supply and one loss, optional and zero by default: no abundance
for it is available and its own gene is not modelled, which is what that
supply absorbs. With LYL1 absent the element loads CREB1 but never
assembles, so the route is silent, which keeps this arm from changing a
standing cell.

Assembly, and what is lumped. CREB1 binds the element first, then LYL1
and EP300 join in one step. The one-step join is a lump: the sources give
no order between the two and no evidence that either can bind the element
without the other, and resolving it would add a state with no measurement
behind it. All three partners are returned when the complex separates, so
none is consumed, and the element is returned with them.

What is left out. ID3, named in the same event, has no stock and no
partner in this cell, so only ID1 is made; adding ID3 would need its own
targets first. The CREB1 kinase input is whatever already marks S133 in
l06_creb1, so NGF itself is not read. The ID1 message is a cohort of its
own with standard decay, and the 10 T ID1 lifetime is borrowed, not
measured.

Supply the element and a LYL1 input and compare id1_mrna, nuclear ID1,
free E47, the CLOCK and BMAL1 pairs, creb1_ps133_cbp and free EP300.
Illustrative, not a prediction. Implemented and parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l06_creb1 import marked
from runs.contributions.l07_auts2 import p300
from runs.contributions.l07_e47 import inhibitor
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Id1CreElement(PromoterBinding):
    source = (
        "PMID 15620361 for CREB1 occupancy of its regulon, this gene "
        "included. One p-S133 CREB1 per effective element, "
        "with the open-dependent 1/(U T) capture and 2 T residence "
        "borrowed from the other single-factor contacts here."
    )


class Id1Coactivators(Component):
    source = (
        "PMID 18160048 and PMID 27128622 for LYL1 in the complex with "
        "EP300. Assume one LYL1 and one EP300 join the loaded element in "
        "one step at the three-partner 1/(U² T) association and 2 T "
        "lifetime borrowed from the ERBB4 repressor assembly of "
        "l04_gfap_erbb4. The order between them is not resolved."
    )
    loaded: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    writer: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    association = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    join = cycle(
        rate=association * loaded * factor * writer,
        per_cycle=[spend(1, loaded), spend(1, factor), spend(1, writer), form(1, assembled)],
        publish_extent=True,
    )
    part = cycle(
        rate=release * assembled,
        per_cycle=[spend(1, assembled), form(1, loaded), form(1, factor), form(1, writer)],
    )


class Id1Output(MNTTemplate):
    source = "PMID 18160048, direction only. One ID1 RNA per allocated completion."


vacant, loaded, assembled, lyl1 = (cell.stock(nucleus, key, U) for key in (
    "id1_cre_element", "id1_cre_creb1_ps133", "id1_cre_creb1_lyl1_ep300", "available_lyl1",
))
message, inactive, busy = (cell.stock(cytosol, "id1_" + key, U)
                           for key in ("mrna", "inactive_mrna", "ribosomes"))
# p-S133 CREB1 and free EP300 keep the one policy each published with
# their owners, and nuclear ID1 gains its one policy with its declaration
# in l07_e47 for the loss added below. LYL1 is declared here and drawn by
# the join and by its loss, and the loaded element by its release and the
# join, so those two policies sit here.
parts: tuple[Component, ...] = (
    Id1CreElement(free=marked, vacant=vacant, bound=loaded, opened=ac.opened,
                  closed=ac.closed).named("l04b_id1_creb1_binding"),
    Id1Coactivators(loaded=loaded, factor=lyl1, writer=p300,
                    assembled=assembled).named("l04b_id1_lyl1_ep300_join"),
    Access(pool=loaded).named("l04b_id1_cre_loaded_access"),
    Access(pool=lyl1).named("l04b_available_lyl1_access"),
    Id1Output(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
              available=assembled, message=message).named("l04b_id1_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l04b_id1_decay"),
    tr.Translation(message=message, free=tr.free, engaged=busy,
                   product=inhibitor).named("l04b_translate_id1"),
    degradation(inhibitor, 0.1 / T,
                source="Nuclear ID1 now has a maker, so it gets one loss. No measured "
                       "half-life is available; borrow the 10 T free nuclear lifetime used here."),
    synthesis(lyl1, 0 * U / T,
              source="Optional nuclear LYL1 input, zero by default: no abundance is available "
                     "and its gene is not modelled, which this supply absorbs."),
    degradation(lyl1, 0.1 / T, source="Borrow the 10 T free nuclear factor lifetime used here."),
)
# One element cohort at the scale the other conditional promoters here use.
start: dict[Stock, Quantity] = {
    vacant: 0.001 * U, loaded: 0 * U, assembled: 0 * U, lyl1: 0 * U,
    message: 0 * U, inactive: 0 * U, busy: 0 * U,
}
