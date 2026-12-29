"""R-HSA-9858918. A MITF-M M-box makes the V-ATPase B2 subunit.

PMID 26092939 (Zhang et al. 2015, abstract read, Drosophila): Mitf directly
controls transcription of all fifteen V-ATPase components through M-box
cis-sites, the coordinated regulation changes holoenzyme activity in vivo,
and through the pump Mitf promotes TORC1, which represses Mitf. Applying
that to the human MITF-M here is the assumption, as in the companion
l09_mitf_atp6v0e1 for the e1 subunit; the event's human references, PMID
31123060 (review), 24477476 and 23401004, give no rate and no human M-box
at this gene.

Where it attaches. l09_atp6v1c1 completes the spare endosomal V1 sector by
putting one C1 on a partial sector called endosomal_v1_without_c, and that
partial pool starts empty with nothing to fill it, so the whole V1 arm of
this cell, the sector l09_atp6ap2 matches to a Golgi V0 and the recycling
endosome pump of l09_atp6v0e1 runs on, could only be driven by hand. This
gives it a source.

One MITF-M dimer occupies an ATP6V1B2 M-box, the element templates a
message from the shared polymerase share, the shared ribosomes translate it
into a free B2 subunit, and that subunit joins an effective remainder,
standing for the rest of the sector, to make the partial V1 that C1 then
completes. The same recruitment law as C1 is reused, so the two subunits
enter on one scale and either can be limiting.

Which promoter changes and what the output feeds. The element competes for
free MITF-M with the PMEL enhancer, the factor's own gene through ALX3, the
ASAH1 element of l09_mitf_asah1 and the e1 element, so the subunit answers
to free dimer, and the message competes for ribosomes. Downstream, more
spare V1 means more Golgi V0 matched in l09_atp6ap2 and more assembled
recycling endosome pump, so endosomal acidification and the NHE6 and ClC-4
exchanges that read it rise, and the ATP those pumps request rises with
them.

Assumed, replaceable: one lumped element with no sequence or position; one
dimer per element; three B subunits per sector lumped into one, the same
bookkeeping l09_atp6v1c1 uses for its matched set; and the remainder pool,
which is an effective stand-in for A3, D, E, F, G and H with no assembly
order and is supplied at zero by default, as the other spare cohorts are,
so the default cell is unchanged.

The dimer starts at zero, so the element stays vacant, and without a
remainder pulse no sector forms either. Compare free B2, partial and
complete V1, matched V0 and endosomal protons across a dimer pulse at a
fixed remainder. Count one dimer per occupied element and one B2 per
partial sector. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l05_mitf import PmelBinding, free as dimer
from runs.contributions.l09_atp6v1c1 import C1Recruitment, partial
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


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


class B2Recruitment(C1Recruitment):
    source = (
        "Reuse the l09_atp6v1c1 recruitment unchanged, 0.5/(U T) assembly "
        "and 0.5/T release, so B2 and C1 enter the sector on one scale, "
        "which is assumed rather than measured. Only the free subunit is "
        "labile, as there."
    )


vacant, bound = (cell.stock(nucleus, key, U) for key in (
    "atp6v1b2_m_box", "atp6v1b2_m_box_mitf_m"))
message, inactive, engaged, subunit, remainder = (cell.stock(cytosol, key, U) for key in (
    "atp6v1b2_mrna", "atp6v1b2_inactive_mrna", "atp6v1b2_ribosomes",
    "free_atp6v1b2", "endosomal_v1_without_b_or_c"))
# The MITF-M dimer keeps its one allocation in l05_mitf, the ribosomes
# theirs in translation, and the partial and complete sectors theirs in
# l09_atp6v1c1 and l09_atp6ap2.
parts: tuple[Component, ...] = (
    MboxElement(factor=dimer, vacant=vacant, bound=bound).named("l09_atp6v1b2_mitf_binding"),
    SubunitOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                  available=bound, message=message).named("l09_atp6v1b2_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l09_atp6v1b2_message_decay"),
    # 511 aa, about 57 kDa (UniProt P21281), on the 35.9 kDa at 1/T mass
    # convention of l04_cebpa.
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=subunit,
                   turnover=(35.9 / 57) / T).named("l09_atp6v1b2_translation"),
    B2Recruitment(c1=subunit, partial=remainder, complete=partial).named("l09_atp6v1b2_recruitment"),
    Access(pool=subunit).named("l09_free_atp6v1b2_access"),
    synthesis(remainder, 0 * U / T,
              source="Optional effective remainder of the V1 sector, as for the other spare cohorts."),
    degradation(subunit, 0.1 / T,
                source="Borrow the 10 T free-C1 lifetime of l09_atp6v1c1. Incorporated subunit is protected."),
)
# The element is genomic and present; the factor is what is conditional.
start: dict[Stock, Quantity] = {vacant: 0.001 * U, bound: 0 * U, message: 0 * U,
                                inactive: 0 * U, engaged: 0 * U, subunit: 0 * U, remainder: 0 * U}
