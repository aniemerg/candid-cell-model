"""R-HSA-9858941. A MITF-M M-box makes the V-ATPase e1 subunit.

PMID 26092939 (Zhang et al. 2015, abstract read, Drosophila): Mitf is a
master regulator of the V-ATPase, directly controlling transcription of
all fifteen components through M-box cis-sites, with the coordinated
regulation changing holoenzyme activity in vivo, and through the pump Mitf
promotes TORC1, which in turn represses Mitf. Transferring that to the
human MITF-M of this cell is the assumption here; the fly paper is the
read evidence, and the human references of the Reactome event, PMID
31123060 (a review), 24477476 and 23401004 (the Rag and TFEB study whose
abstract mentions MITF only in passing), add no rate and no human M-box at
this gene.

l09_atp6v0e1 declares the ER e1 subunit with an optional input fixed at
zero, inserts one e1 into the V0 kit of l09_atp6v0c, and runs the recycling
endosome pump on the assembled V0 with V1 and mRAVE. The subunit had no
source, so that route could only be driven by hand.

One MITF-M dimer occupies an ATP6V0E1 M-box, the occupied element templates
a message from the shared polymerase completion share, and the shared
ribosomes translate it into that same ER subunit pool, which now has one
owner for its supply here instead of the zero-rate input, which is removed.

Which promoter changes and where the output goes. The element competes for
free MITF-M with the PMEL enhancer, the factor's own gene through ALX3, the
ASAH1 element of l09_mitf_asah1 and the HINT1 and LEF1 contacts, so the
subunit answers to how much dimer is free. Downstream, e1 insertion gives
the V0 sector of l09_atp6v0c, the assembled recycling endosome pump, its
proton transport with the NHE6 and ClC-4 exchanges that read it, and the
message competes for ribosomes with every other template. The fly paper's
loop back through TORC1 is not built: this cell's mTORC1 does not act on
MITF-M.

Assumed and not measured: one lumped element for the gene with no sequence
or position, one dimer per element, direct binding rather than an indirect
effect, and that the other fourteen components stay sufficient, so this
single subunit is the only one made here and the coordination the paper
reports is not represented.

The dimer starts at zero, so the element stays vacant and the subunit pool
stays empty, exactly as the removed zero-rate input left it, and the
default cell is unchanged. Compare e1, assembled V0, endosomal protons and
PMEL output across a dimer pulse. Count one dimer per occupied element and
one e1 per V0. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l05_mitf import PmelBinding, free as dimer
from runs.contributions.l09_atp6v0e1 import e1
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class MboxElement(PmelBinding):
    source = (
        "PMID 26092939 for M-box control of the V-ATPase genes, in the fly. "
        "Borrow the PMEL enhancer values of l05_mitf unchanged, 1/(U T) "
        "capture and 0.5/T release, with one dimer per element and one "
        "element per gene. No constant is reported for any M-box here."
    )


class SubunitOutput(MNTTemplate):
    source = (
        "Direction only from PMID 26092939. Borrow the l04_mnt completion "
        "share per occupied element and its message decay. No transcription "
        "rate or fold is reported for this gene."
    )


vacant, bound = (cell.stock(nucleus, key, U) for key in (
    "atp6v0e1_m_box", "atp6v0e1_m_box_mitf_m"))
message, inactive, engaged = (cell.stock(cytosol, key, U) for key in (
    "atp6v0e1_mrna", "atp6v0e1_inactive_mrna", "atp6v0e1_ribosomes"))
# The MITF-M dimer keeps its one allocation in l05_mitf, the ribosomes
# theirs in translation, and the e1 subunit its declaration, its insertion
# step and its start in l09_atp6v0e1.
parts: tuple[Component, ...] = (
    MboxElement(factor=dimer, vacant=vacant, bound=bound).named("l09_atp6v0e1_mitf_binding"),
    SubunitOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                  available=bound, message=message).named("l09_atp6v0e1_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l09_atp6v0e1_message_decay"),
    # 81 aa, about 9 kDa (UniProt O15342), on the 35.9 kDa at 1/T mass
    # convention of l04_cebpa, so completion is fast for this small chain.
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=e1,
                   turnover=(35.9 / 9) / T).named("l09_atp6v0e1_translation"),
)
# The element is genomic and present; the factor is what is conditional.
start: dict[Stock, Quantity] = {vacant: 0.001 * U, bound: 0 * U, message: 0 * U,
                                inactive: 0 * U, engaged: 0 * U}
