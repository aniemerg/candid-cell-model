"""R-HSA-9858912. The same M-box route makes the V-ATPase C1 subunit.

PMID 26092939 (Zhang et al. 2015, abstract read, Drosophila): Mitf directly
controls transcription of all fifteen V-ATPase components through M-box
cis-sites, and that coordinated regulation changes holoenzyme activity in
vivo. Applying it to the human MITF-M is the assumption, as in
l09_mitf_atp6v0e1 for e1 and l09_mitf_atp6v1b2 for B2; the event's human
references, PMID 31123060 (review), 24477476 and 23401004, give no rate
and no human M-box at this gene.

l09_atp6v1c1 declares free C1 with an optional input fixed at zero and puts
one C1 on the partial sector that l09_mitf_atp6v1b2 now fills, completing
the spare endosomal V1 that l09_atp6ap2 matches to a Golgi V0 and that the
recycling endosome pump of l09_atp6v0e1 runs on. The subunit had no source.

One MITF-M dimer occupies an ATP6V1C1 M-box, the element templates a message
from the shared polymerase share, and the shared ribosomes translate it into
that same free C1 pool, which now has one owner for its supply here instead
of the zero-rate input, which is removed.

Which promoter changes and what the output feeds. The element competes for
free MITF-M with the PMEL enhancer, the factor's own gene through ALX3, the
ASAH1 element and the e1 and B2 elements, so with one dimer pool the three
subunit genes compete with each other, which is the coordination the fly
paper describes turned into a shared limit rather than a shared promoter.
The message competes for ribosomes. Downstream, C1 completes the sector,
so more V0 is matched and more assembled pump acidifies the recycling
endosome for the NHE6 and ClC-4 exchanges, at the ATP those pumps request.

Assumed, replaceable: one lumped element with no sequence or position, one
dimer per element, direct binding, and C1 as one subunit per sector, the
bookkeeping l09_atp6v1c1 already states.

The dimer starts at zero, so the element stays vacant and the C1 pool stays
empty, exactly as the removed zero-rate input left it, and the default cell
is unchanged. Compare free C1, complete V1, matched V0 and endosomal
protons across a dimer pulse. Count one dimer per occupied element.
Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l05_mitf import PmelBinding, free as dimer
from runs.contributions.l09_atp6v1c1 import c1
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class MboxElement(PmelBinding):
    source = (
        "PMID 26092939 for M-box control of the V-ATPase genes, in the fly. "
        "Borrow the PMEL enhancer values of l05_mitf unchanged, 1/(U T) "
        "capture and 0.5/T release, one dimer per element and one element "
        "per gene. No constant is reported for any M-box here."
    )


class SubunitOutput(MNTTemplate):
    source = (
        "Direction only from PMID 26092939. Borrow the l04_mnt completion "
        "share per occupied element and its message decay."
    )


vacant, bound = (cell.stock(nucleus, key, U) for key in (
    "atp6v1c1_m_box", "atp6v1c1_m_box_mitf_m"))
message, inactive, engaged = (cell.stock(cytosol, key, U) for key in (
    "atp6v1c1_mrna", "atp6v1c1_inactive_mrna", "atp6v1c1_ribosomes"))
# The MITF-M dimer keeps its one allocation in l05_mitf, the ribosomes theirs
# in translation, and free C1 its declaration, policy, loss and start in
# l09_atp6v1c1.
parts: tuple[Component, ...] = (
    MboxElement(factor=dimer, vacant=vacant, bound=bound).named("l09_atp6v1c1_mitf_binding"),
    SubunitOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                  available=bound, message=message).named("l09_atp6v1c1_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l09_atp6v1c1_message_decay"),
    # 382 aa, about 44 kDa (UniProt P21283), on the 35.9 kDa at 1/T mass
    # convention of l04_cebpa.
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=c1,
                   turnover=(35.9 / 44) / T).named("l09_atp6v1c1_translation"),
)
# The element is genomic and present; the factor is what is conditional.
start: dict[Stock, Quantity] = {vacant: 0.001 * U, bound: 0 * U, message: 0 * U,
                                inactive: 0 * U, engaged: 0 * U}
