"""Silence an S100B promoter cohort with the ERBB4 s80:TAB2:NCOR1 complex,
and follow the S100B that is no longer made to the p53 it would have held.

Reactome R-HSA-8954179 "S100B gene expression is inhibited by
ERBB4:TAB2:NCOR1" (human release 99, BlackBoxEvent, in R-HSA-1251985
Nuclear signaling by ERBB4), the sibling of the GFAP event R-HSA-1253321
that l04_gfap_erbb4 implements.

Measured context for the repression. PMID 17018285 (Sardi et al., Cell
2006, rodent neural precursors) is the source for both events:
neuregulin-stimulated, presenilin-dependent cleavage frees the ERBB4
intracellular domain, which joins TAB2 and N-CoR, enters the nucleus and
represses astrocytic genes, S100B among them, delaying astrogenesis. It
gives direction and order, no rate, occupancy or stoichiometry beyond
1:1:1.

What is reused. The repressor complex itself is l04_gfap_erbb4's
erbb4_s80_tab2_ncor1, assembled there from the s80 fragment of
l07_erbb4_s80_esr1, TAB2 of l09_tab2 and nuclear NCOR1 of l10_ppara, and
it keeps its one allocation policy there. This file adds only the second
target gene: a promoter cohort, its message, its translation and the
protein, with no second assembly step. The two genes now compete for the
same complex, so silencing S100B and silencing GFAP trade against each
other, and through the complex each one still withholds one TAB2 from
TAK1 and Beclin and one NCOR1 from the nuclear receptor sites.

Where the output goes. S100B binds the p53 C-terminal domain: PMID
30855964 (Iida et al., J Chem Theory Comput 2019) characterises that
complex structurally, and in human cells PMID 27501952 (Yang et al., Stem
Cells 2017) and PMID 36899866 (Roy Choudhury et al., Cells 2023) show the
functional consequence, the latter restoring p53-mediated apoptosis in
melanoma cells when S100B is suppressed. So S100B here reversibly holds
competent p53 sets, the pool l09_rnf38 declares and allocates, which the
CDKN1A p53 site of l07_taf3_reader, the PTCHD4 element of l06_ptchd4 and
the other p53 contacts draw on. Neuregulin input therefore reaches p21:
more repressor complex means less S100B, more free p53 sets and more p53
at its elements. That is the connection this event needed; the Reactome
event itself stops at the message.

Assumed and omitted. One complex per promoter and complete silencing
while held, an upper bound, as in the GFAP arm. The cohort's basal output
absorbs the unmodelled gliogenic drive. One S100B unit per p53 set: the
functional species is the S100B dimer binding two p53 C-terminal
domains, and neither the dimerisation nor that 2:1 stoichiometry is
resolved here, which is the first thing to fix. S100B is translated
straight into a nuclear-competent pool with import absorbed, a defensible
lumping for a 10 kDa protein but still a lumping, and the secreted,
RAGE-facing fraction is left out entirely. The p53 contact is
calcium-dependent in the structural work, and this cell has no nuclear
calcium pool to gate it with, so that dependence is unknown here, not
zero. S100B now has a maker, so its free form gets one first-order loss,
which it lacked; no rate for it is available, so the 10 T lifetime is
borrowed.

Conditional, as the GFAP arm is: the promoter cohort is supplied at
0.001 U but the s80 fragment is zero by default, so in a cell without
neuregulin signalling the gene simply runs and no p53 is held.

Compare a neuregulin pulse with none, following s100b_mrna, nuclear
S100B, free competent p53 sets, cdkn1a_p53 occupancy and the GFAP arm's
promoter cohort. Illustrative, not a prediction. Implemented and parsed
only, not run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l04_gfap_erbb4 import GfapOutput, GfapSilencing, complexed
from runs.contributions.l09_rnf38 import p53
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class S100bSilencing(GfapSilencing):
    source = (
        "PMID 17018285 names S100B with GFAP among the repressed "
        "astrocytic genes. Same one complex per promoter, 1/(U T) "
        "accessible encounter and 2 T residence as the GFAP arm."
    )


class S100bOutput(GfapOutput):
    source = (
        "Open promoters take the same small l04_mnt Pol II completion "
        "share as the GFAP arm, with processing and export rapid. "
        "Silenced promoters give none."
    )


class P53Holding(Component):
    source = (
        "PMID 30855964 for the complex with the p53 C-terminal domain and "
        "PMIDs 27501952 and 36899866 for inhibition of p53 function in "
        "human cells. No affinity or rate is reported, so borrow the "
        "1/(U T) encounter and 2 T residence used for the other nuclear "
        "contacts here. One S100B unit per competent p53 set, with the "
        "dimer and the 2:1 reading unresolved. Both partners are returned "
        "intact, so neither is consumed by holding."
    )
    factor: Stock = reads_amount(U)
    sets: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    hold = cycle(rate=association * factor * sets,
                 per_cycle=[spend(1, factor), spend(1, sets), form(1, held)], publish_extent=True)
    free_again = cycle(rate=release * held,
                       per_cycle=[spend(1, held), form(1, factor), form(1, sets)])


gene, silenced, protein, held = (cell.stock(nucleus, key, U) for key in (
    "s100b_promoter_open", "s100b_promoter_s80_tab2_ncor1", "nuclear_s100b", "s100b_p53_sets",
))
message, inactive, busy = (cell.stock(cytosol, key, U) for key in (
    "s100b_mrna", "s100b_inactive_mrna", "s100b_ribosomes",
))
# The repressor complex keeps its policy in l04_gfap_erbb4, competent p53
# sets theirs in l09_rnf38 and the ribosome pool its own. Nuclear S100B is
# drawn by p53 holding and by its loss, so its policy is published here.
# The promoter states, the message and the held complex have one draw each.
parts: tuple[Component, ...] = (
    S100bSilencing(free=complexed, vacant=gene, bound=silenced, opened=ac.opened,
                   closed=ac.closed).named("l04b_s100b_promoter_silencing"),
    S100bOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                available=gene, message=message).named("l04b_s100b_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l04b_s100b_decay"),
    tr.Translation(message=message, free=tr.free, engaged=busy,
                   product=protein).named("l04b_translate_s100b"),
    P53Holding(factor=protein, sets=p53, held=held).named("l04b_s100b_p53_holding"),
    Access(pool=protein).named("l04b_nuclear_s100b_access"),
    degradation(protein, 0.1 / T,
                source="No S100B half-life is available here; borrow the 10 T free nuclear "
                       "protein lifetime used elsewhere, now that the gene gives it a maker."),
)
# A supplied glial precursor cohort, with the protein and complexes empty.
start: dict[Stock, Quantity] = {
    gene: 0.001 * U, silenced: 0 * U, protein: 0 * U, held: 0 * U,
    message: 0 * U, inactive: 0 * U, busy: 0 * U,
}
