"""R-HSA-9858924. The same M-box route makes the V-ATPase G1 subunit.

PMID 26092939 (Zhang et al. 2015, abstract read, Drosophila): Mitf directly
controls transcription of all fifteen V-ATPase components through M-box
cis-sites, and that coordinated regulation changes holoenzyme activity in
vivo. Applying it to the human MITF-M is the assumption, as in
l09_mitf_atp6v0e1 for e1, l09_mitf_atp6v1b2 for B2 and l09_mitf_atp6v1c1
for C1; the event's human references, PMID 31123060 (review), 24477476 and
23401004, give no rate and no human M-box at this gene.

No new pool. l08_atp6v1e1 already declares free G1 (`free_atp6v1g1`) with
its access policy, first-order loss and start, and consumes it: one G1 per
EG heterodimer, three heterodimers per V1 (human V-ATPase cryo-EM,
PMID 33065002), feeding the stalk, the a3b3df core steps and the H scaffold
of l09_atp6v1h. Its supply was an optional zero-rate input; this module is
now its one owner, and that zero-rate synthesis is removed there, leaving
E1's untouched.

One MITF-M dimer occupies an ATP6V1G1 M-box, the element templates a message
from the shared polymerase share, and the shared ribosomes translate it into
that same free G1 pool.

Which promoter changes and what the output feeds. The element competes for
free MITF-M with the PMEL enhancer, the factor's own gene through ALX3, the
ASAH1 element and the e1, B2 and C1 elements, so with one dimer pool the
four subunit genes compete with each other, which is the coordination the fly
paper describes turned into a shared limit rather than a shared promoter.
The message competes for ribosomes. Downstream, G1 pairs with E1 into
peripheral stalks, three of which complete the V1 core that l09_atp6v1h
scaffolds and l09_atp6v1c1 caps, so more V0 is matched and more assembled
pump acidifies the recycling endosome for the NHE6 and ClC-4 exchanges, at
the ATP those pumps request.

Assumed, replaceable: one lumped element with no sequence or position, one
dimer per element, direct binding, and G1 at all three EG sites with no G2
or G3 competition, the bookkeeping l08_atp6v1e1 already states. PMID
35579278 and PMID 29449567 give hepatocyte totals and half-lives for other
subunits but no free-G1 figure and no map from T to hours, so no measured
synthesis rate is available here; the borrowed PMEL and l04_mnt constants
absorb promoter strength, message yield and element occupancy together.

The dimer starts at zero, so the element stays vacant and the G1 pool stays
empty, exactly as the removed zero-rate input left it, and the default cell
is unchanged. Compare free G1, EG stalks, complete V1, matched V0 and
endosomal protons across a dimer pulse. Count one dimer per occupied
element. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l05_mitf import PmelBinding, free as dimer
from runs.contributions.l08_atp6v1e1 import g1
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
    "atp6v1g1_m_box", "atp6v1g1_m_box_mitf_m"))
message, inactive, engaged = (cell.stock(cytosol, key, U) for key in (
    "atp6v1g1_mrna", "atp6v1g1_inactive_mrna", "atp6v1g1_ribosomes"))
# The MITF-M dimer keeps its one allocation in l05_mitf, the ribosomes theirs
# in translation, and free G1 its declaration, policy, loss and start in
# l08_atp6v1e1.
parts: tuple[Component, ...] = (
    MboxElement(factor=dimer, vacant=vacant, bound=bound).named("l09_atp6v1g1_mitf_binding"),
    SubunitOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                  available=bound, message=message).named("l09_atp6v1g1_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l09_atp6v1g1_message_decay"),
    # 118 aa, about 13.7 kDa (UniProt O75348), on the 35.9 kDa at 1/T mass
    # convention of l04_cebpa.
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=g1,
                   turnover=(35.9 / 13.7) / T).named("l09_atp6v1g1_translation"),
)
# The element is genomic and present; the factor is what is conditional.
start: dict[Stock, Quantity] = {vacant: 0.001 * U, bound: 0 * U, message: 0 * U,
                                inactive: 0 * U, engaged: 0 * U}
