"""OCT4 with SOX2 drives an FGF2 gene that feeds the external ligand.

Reactome R-HSA-2972960 (release 99, nucleoplasm): POU5F1 (OCT4),
SOX2 and NANOG bind the FGF2 promoter. Boyer et al. 2005 (Cell,
PMID 16153702), human embryonic stem cells, genome-scale location
analysis: OCT4, SOX2 and NANOG co-occupy a substantial part of
their targets. Babaie et al. 2007 (PMID 17068183), OCT4 knockdown
in a human ES line, places SOX2 and NANOG under OCT4. Greber et al.
2007 (BMC Dev Biol 7:46, PMID 17506876): silencing the core
transcription factors in human EC cells highlights autocrine FGF
signalling for self-renewal, the functional link used here for
direction. Lister et al. 2009 (Nature 462:315, PMID 19829295) is a
methylome survey and sets nothing here. None of these gives an
element, a rate or an occupancy.

FGF2 had no source. The external FGF2 of l05_hpse was a closed
pulse, which SDC1, SDC2 and SDC4 presentation, matrix perlecan,
heparanase shedding and FGFR binding all draw on. This file gives
it one, under the core factors.

Model. Reuse the concerted CompositeBinding of l07_oct4_autoloop:
one free nuclear OCT4 (l06_oct4) and one available SOX2 (l05_sox2)
take a supplied FGF2 element together, and both return on release.
The occupied element takes the l04_mnt completion share, the
message decays through the shared route and is translated on shared
ribosomes into a nascent cytosolic 18 kDa pool. That pool is
released to the external FGF2 of l05_hpse in one first-order step.

What its output feeds. Released ligand raises external FGF2, so
syndecan presentation, matrix perlecan capture, the MMP3 fragment
carrier, heparanase-shed chains and receptor binding all see more,
and the internalisation route of l12_cep57 more cargo. Since the
core factors also run their own autoregulatory element in
l07_oct4_autoloop, OCT4 and SOX2 now divide between the two
elements, and the POU5F1 arm and this one compete for the same
factors: a pluripotent nucleus buys FGF2 output at the cost of its
own loop, which is the autocrine arrangement PMID 17506876 reports.

Conditional on a pluripotent nucleus. The element, OCT4 and SOX2
all start at zero, so nothing changes in the default cell. Supply
0.001 U of background locus weight, as for the POU5F1 element.

Assumed. One OCT4 and one SOX2 per element, with the 1/(U² T)
concerted capture and 2 T residence of l07_oct4_autoloop. NANOG,
the third member of the event's complex, has no stock in this cell
and is left out: unknown, not zero, and the pair stands for the
trio. Release at 0.5/T is a lumped step: FGF2 has no signal
peptide, so the module deliberately does not route it through SEC61
or COPII, and the actual unconventional export is unresolved here.
The 18 kDa form is taken as the product, matching the cargo of
l12_cep57, and the higher initiation variants are not separated.
No loss is given to the nascent pool beyond release. Implemented
without a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs import accessibility as ac
from runs.contributions import l06_oct4 as pou, transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l05_hpse import fgf2
from runs.contributions.l05_sox2 import free as sox2
from runs.contributions.l07_oct4_autoloop import CompositeBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class Fgf2Output(MNTTemplate):
    source = (
        "PMID 17506876 for direction only: the core factors sustain "
        "autocrine FGF signalling. Borrow the l04_mnt completion share "
        "per occupied element, with rapid processing and export."
    )


class UnconventionalRelease(Component):
    source = (
        "FGF2 carries no signal peptide, so SEC61 and COPII are "
        "deliberately not used. Assume one lumped first-order release "
        "at 0.5/T, a 2 T residence in the nascent pool. The route "
        "itself is unresolved and no rate is measured."
    )
    nascent: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    release = parameter(0.5 / T, nonnegative=True)
    expose = flow(source=nascent, target=outside, rate=release * nascent, publish_total=True)


vacant, bound = sites = tuple(cell.stock(nucleus, key, U) for key in (
    "fgf2_element_vacant", "fgf2_oct4_sox2",
))
message, inactive, engaged, nascent = cytosolic = tuple(cell.stock(cytosol, key, U) for key in (
    "fgf2_mrna", "fgf2_inactive_mrna", "fgf2_ribosomes", "nascent_fgf2_18k",
))
# SOX2 keeps its one policy in l05_sox2, free OCT4 its own in l06_oct4
# and external FGF2 its own in l09_perlecan_fgf2, which this module only
# adds to. Every stock declared here is drawn by one component.
parts: tuple[Component, ...] = (
    CompositeBinding(first=pou.oct4, second=sox2, vacant=vacant, bound=bound, opened=ac.opened,
                     closed=ac.closed).named("l04_fgf2_oct4_sox2_binding"),
    Fgf2Output(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
               available=bound, message=message).named("l04_fgf2_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l04_fgf2_message_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged,
                   product=nascent).named("l04_translate_fgf2"),
    UnconventionalRelease(nascent=nascent, outside=fgf2).named("l04_fgf2_release"),
)
start: dict[Stock, Quantity] = {vacant: 0.001 * U, bound: 0 * U, **{s: 0 * U for s in cytosolic}}
