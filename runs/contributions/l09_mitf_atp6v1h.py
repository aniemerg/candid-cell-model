"""R-HSA-9858916. The same M-box route makes the V-ATPase H subunit.

PMID 26092939 (Zhang et al. 2015, abstract read, Drosophila): Mitf directly
controls transcription of all fifteen V-ATPase components through M-box
cis-sites, and that coordinated regulation changes holoenzyme activity in
vivo. Applying it to the human MITF-M is the assumption, as in
l09_mitf_atp6v0e1 for e1, l09_mitf_atp6v1b2 for B2, l09_mitf_atp6v1c1 for C1
and l09_mitf_atp6v1g1 for G1; the event's human references, PMID 31123060
(review), 24477476 and 23401004, give no rate and no human M-box at this
gene.

No new pool. l09_atp6v1h already declares free H (`free_atp6v1h`) with its
access policy, first-order loss and start, and consumes it: one H per
C-deficient scaffold (human V-ATPase structures, PMID 33065002, one H per
holoenzyme), which makes the C-deficient V1 that l09_atp6v1c1 caps. Its
supply was an optional zero-rate input; this module is now its one owner,
and that zero-rate synthesis is removed there.

One MITF-M dimer occupies an ATP6V1H M-box, the element templates a message
from the shared polymerase share, and the shared ribosomes translate it into
that same free H pool.

Which promoter changes and what the output feeds. The element competes for
free MITF-M with the PMEL enhancer, the factor's own gene through ALX3, the
ASAH1 element and the e1, B2, C1 and G1 elements, so with one dimer pool the
five subunit genes compete with each other, which is the coordination the fly
paper describes turned into a shared limit rather than a shared promoter.
The message competes for ribosomes. Downstream, H converts the EG-stalked
scaffold of l08_atp6v1e1 into the C-deficient V1, C1 completes it, more V0 is
matched by l09_atp6ap2, and more assembled pump acidifies the recycling
endosome for the NHE6 and ClC-4 exchanges, at the ATP those pumps request.
H is also what l09_atp6v1h uses to separate catalytic competence from
physical assembly, so a dimer pulse moves competent pumps, not just parts.

Assumed, replaceable: one lumped element with no sequence or position, one
dimer per element, direct binding, and H as one subunit per sector arriving
before C1, the bookkeeping l09_atp6v1h already states. PMID 29449567 gives
hepatocyte H half-lives of 45.286 and 45.56 h but no map from T to hours and
no free-H pool, so no measured synthesis rate is available here; the
borrowed PMEL and l04_mnt constants absorb promoter strength, message yield
and element occupancy together.

The dimer starts at zero, so the element stays vacant and the H pool stays
empty, exactly as the removed zero-rate input left it, and the default cell
is unchanged. Compare free H, C-deficient V1, complete V1, matched V0 and
endosomal protons across a dimer pulse. Count one dimer per occupied
element. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l05_mitf import PmelBinding, free as dimer
from runs.contributions.l09_atp6v1h import h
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
    "atp6v1h_m_box", "atp6v1h_m_box_mitf_m"))
message, inactive, engaged = (cell.stock(cytosol, key, U) for key in (
    "atp6v1h_mrna", "atp6v1h_inactive_mrna", "atp6v1h_ribosomes"))
# The MITF-M dimer keeps its one allocation in l05_mitf, the ribosomes theirs
# in translation, and free H its declaration, policy, loss and start in
# l09_atp6v1h.
parts: tuple[Component, ...] = (
    MboxElement(factor=dimer, vacant=vacant, bound=bound).named("l09_atp6v1h_mitf_binding"),
    SubunitOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                  available=bound, message=message).named("l09_atp6v1h_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l09_atp6v1h_message_decay"),
    # 483 aa, about 55.9 kDa (UniProt Q9UI12), on the 35.9 kDa at 1/T mass
    # convention of l04_cebpa.
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=h,
                   turnover=(35.9 / 55.9) / T).named("l09_atp6v1h_translation"),
)
# The element is genomic and present; the factor is what is conditional.
start: dict[Stock, Quantity] = {vacant: 0.001 * U, bound: 0 * U, message: 0 * U,
                                inactive: 0 * U, engaged: 0 * U}
