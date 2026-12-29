"""TLX with atrophin and CoREST silences a PTEN promoter element.

Reactome R-HSA-6807077 (release 99, nucleoplasm): NR2E1 associated
with transcription repressors binds the PTEN promoter, the complex
being NR2E1 (TLX) with ATN1 (atrophin-1), HDAC2 and KDM1A. The three
event references are the ones l07_pten_p53 already names as the
source for putting TLX with atrophin, HDAC3, HDAC5 and LSD1 on this
promoter: PMIDs 16702404, 17873065 and 18391013. None gives an
element, an occupancy, a fold change or a rate.

The repressor that module left out. l07_pten_p53 built the p53 arm of
the PTEN gene and listed TLX among the regulators it did not assign;
l04_pten_maf1 then added the MAF1 arm. This is the TLX arm, and it is
the first repressing one: both existing arms are elements that produce
only when their activator is bound, so a repressor needs an element
that produces when it is free. This file supplies one and silences it,
writing into the same induced PTEN message.

New stocks. NR2E1 and ATN1 had none. Both are declared here with one
supply and one loss each, and nowhere else, and both are supplied, so
that the element is repressed at rest and the repression is something
a comparison can lift. The deacetylase and demethylase of the event
need nothing new: the RCOR1:HDAC2:CoREST complex of l07_corest, which
l07_lsd1 oxidises K4 with and which SAMD1, L3MBTL3 and JADE2 also
draw on, carries both activities in one pool, with its one policy in
l09_jade2.

Model. NR2E1, ATN1 and one CoREST complex assemble in one concerted
reversible step, and all three return on release. The complex takes a
vacant TLX-responsive PTEN element with the open-chromatin gate; the
vacant element takes the l04_mnt completion share and the silenced one
writes nothing. The message, its decay and its translation into the
new PTEN of l06_mir137 stay with l07_pten_p53.

What changes. PTEN now has a repressed arm, so the phosphatase falls
when TLX and atrophin are present and rises when either is withdrawn.
Downstream, less PTEN means less substrate for FRK marking, STUB1
docking and the PTEN deubiquitinase, and more PIP3 left for the AKT
routes that PTEN opposes. Each complex formed is one CoREST withheld
from K4 oxidation at the SAMD1 and L3MBTL3 sites and from JADE2
handling, so repressing PTEN costs the same demethylase that other
loci use. Sum the vacant and silenced states for the element.

Assumed. One of each partner per complex and one complex per element,
with the 1/(U² T) concerted association and 2 T residence used for
other concerted assemblies and the open-dependent 1/(U T) encounter
for the element. The references put the complex on the promoter; none
of these rates is measured. Treating the silenced element as wholly
unproductive is an upper bound. HDAC3 and HDAC5, which l07_pten_p53
also lists for this complex, are left to the CoREST pool's HDAC2:
separating them is unknown here, not zero. No deacetylation or
demethylation reaction is written for the bound complex, so the
repression acts by occupancy alone. Implemented without a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import l07_pten_p53 as gene, transcription as tx
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_corest import corest
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class RepressorAssembly(Component):
    source = (
        "R-HSA-6807077; PMIDs 16702404, 17873065 and 18391013 put TLX "
        "with atrophin and a deacetylase and demethylase on this "
        "promoter. One of each per complex. Assume a concerted "
        "1/(U² T) association and 2 T residence, as for other concerted "
        "nuclear assemblies. The order of binding is absorbed here."
    )
    factor: Stock = reads_amount(U)
    atrophin: Stock = reads_amount(U)
    eraser: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    association = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    join = cycle(rate=association * factor * atrophin * eraser,
                 per_cycle=[spend(1, factor), spend(1, atrophin), spend(1, eraser),
                            form(1, assembled)], publish_extent=True)
    separate = cycle(rate=release * assembled,
                     per_cycle=[spend(1, assembled), form(1, factor), form(1, atrophin),
                                form(1, eraser)])


class TlxElement(PromoterBinding):
    source = (
        "PMIDs 16702404, 17873065 and 18391013: the complex is on the "
        "PTEN promoter. One complex per element. Borrow the "
        "open-dependent 1/(U T) encounter and 2 T residence of the "
        "other promoter contacts in this cell."
    )


class TlxElementOutput(MNTTemplate):
    source = (
        "Direction only: this is the repressed arm, so the vacant "
        "element takes the l04_mnt completion share and the silenced "
        "one writes nothing, an upper bound on the repression."
    )


factor, atrophin, assembled = partners = tuple(cell.stock(nucleus, key, U) for key in (
    "free_nr2e1", "free_atn1", "nr2e1_atn1_rcor1_hdac2_corest",
))
vacant, silenced = element = tuple(cell.stock(nucleus, key, U) for key in (
    "pten_tlx_element_vacant", "pten_tlx_element_silenced",
))
# The CoREST complex keeps its one policy in l09_jade2, and the induced
# PTEN message its decay and translation in l07_pten_p53. Assembly and
# loss draw each new partner, so those two policies are owned here.
# The assembled complex, drawn by its release and by element binding,
# takes its policy here as well. Both element states have one draw.
parts: tuple[Component, ...] = (
    synthesis(factor, 0.1 * U / T, source=(
        "Assume supply balancing loss at 1 U free NR2E1, so the element "
        "is repressed at rest. Its amount here is not measured.")),
    degradation(factor, 0.1 / T, source="Assume a 10 T lifetime for free NR2E1. Assembled NR2E1 is exempt."),
    synthesis(atrophin, 0.1 * U / T, source="Assume supply balancing loss at 1 U free ATN1."),
    degradation(atrophin, 0.1 / T, source="Assume the same 10 T lifetime. Assembled ATN1 is exempt."),
    RepressorAssembly(factor=factor, atrophin=atrophin, eraser=corest,
                      assembled=assembled).named("l04_pten_tlx_assembly"),
    TlxElement(free=assembled, vacant=vacant, bound=silenced, opened=ac.opened,
               closed=ac.closed).named("l04_pten_tlx_binding"),
    TlxElementOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                     available=vacant, message=gene.message).named("l04_pten_tlx_output"),
    RemodelerAccess(pool=factor).named("l04_free_nr2e1_access"),
    RemodelerAccess(pool=atrophin).named("l04_free_atn1_access"),
    RemodelerAccess(pool=assembled).named("l04_pten_tlx_complex_access"),
)
start: dict[Stock, Quantity] = {
    factor: 0 * U, atrophin: 0 * U, assembled: 0 * U, vacant: 0.001 * U, silenced: 0 * U,
}
