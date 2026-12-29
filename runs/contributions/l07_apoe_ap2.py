"""The APOE promoter the DEK measurement used, with and without DEK.

R-HSA-8869590: APOE gene transcription is stimulated by the complex of
the TFAP2A homodimer and DEK. Its reference is PMID 12595566, the same
paper l04_dek_tfap2a reads for the sibling binding event R-HSA-8869580.

Measured. PMID 12595566 found DEK bound to AP-2alpha by affinity
chromatography and in cultured cells, showed that DEK stimulated
AP-2alpha transactivation of an APOE promoter reporter, and its gel
shifts suggested that DEK enhances AP-2alpha DNA binding. No affinity,
occupancy, element position or fold change is given. The reporter is
the APOE promoter specifically, so this is the element that
measurement was made on.

Why this element and not another. l04_dek_tfap2a built the DEK pairing
and then had to put the DEK-bound dimer on the TGFA promoter of
l07_tfap2a_tgfa, because, as it says, the APOE promoter of the
measurement has no stock. This file gives that promoter its stock, so
the DEK effect now acts where it was measured as well as where it was
borrowed. Nothing in l04_dek_tfap2a changes; its TGFA route stays, and
the two elements now compete for the same DEK-bound dimer.

Model. One APOE element, taken either by a bare AP-2alpha homodimer or
by a DEK-bound one, the two states mutually exclusive on one footprint
as elsewhere in this cell. Reuse the classes of the two files that
already encode this chemistry: the open-dependent 1/(U T) capture and
2 T residence of the bare dimer, and for the DEK-bound dimer twice that
encounter with the same residence, which is how l04_dek_tfap2a renders
the gel-shift result. Both occupied states template at the same
l04_mnt completion share, so DEK acts here only by raising occupancy,
which is the one part of its effect that has a measured direction; a
separate weight for the DEK-bound state would be an invention. The
twofold encounter ratio itself is assumed, as it is there.

What another component sees. Each occupied APOE element withdraws one
AP-2alpha homodimer, or one DEK-bound dimer, from the TGFA element of
l07_tfap2a_tgfa and from the RB1-bound CDH1 footprint of l07_tfap2a,
and the DEK-bound route withdraws DEK with it, so TGFA message, CDH1
message and available RB1 all answer to APOE promoter occupancy. The
element draws its share of productive Pol II against the ACTB and
ALDH2 background, and the new message draws the shared ribosome pool.
Both AP-2alpha states, free DEK and the DEK-dimer pair keep their one
policy each with their owners.

Where the chain stops, and why. Translation and one first-order
secretion step carry the chain to an extracellular APOE pool, with the
secretion component reused from the adiponectin route of
l07_adipoq_pparg: 0.5/T, a 2 T interval from completed chain to
secreted protein, absorbing signal peptide cleavage, transit,
glycosylation and exocytosis. The natural next step is APOE as a
ligand on the LDL receptor, which this cell makes in
l07_srebp1_release and endocytoses in l11_ap2a1, but APOE reaches that
receptor on a lipoprotein particle, and neither the particle nor the
mature surface receptor form is resolved here. One secreted unit is
therefore one chain equivalent and not a binding-competent particle,
and the receptor step is unknown rather than zero. A first-order
clearance of 0.05/T is owned here for the extracellular pool, standing
for diffusion out of the pericellular space; without it the pool would
only integrate. No rate was found for a single-cell boundary.

Amounts. Allocate 0.001 U of the 1 U background locus weight, the
figure the other single promoters in this cell use; it absorbs the
unmeasured share of Pol II this gene takes. The element starts vacant
and both AP-2alpha supplies are optional pulses in their owners, so
nothing happens in the generic baseline.

Compare matched AP-2alpha supply with free DEK at its 1 U standing
value and at zero, and follow APOE message and secreted protein, TGFA
and CDH1 output, available RB1, and the dimer and DEK the other
elements lose. Implemented and parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import l04_dek_tfap2a as dek, l07_tfap2a as ap2, transcription as tx, translation as tr
from runs.contributions.l07_adipoq_pparg import AdiponectinSecretion
from runs.contributions.l07_tfap2a_tgfa import Ap2Site, TgfaOutput
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class ApoeAp2Site(Ap2Site):
    source = (
        "PMID 12595566 for the element. Keep the bare-dimer "
        "open-dependent 1/(U T) capture and 2 T residence of the TGFA "
        "site, so the two promoters differ only in their weight."
    )


class ApoeDekSite(dek.DekAp2Site):
    source = (
        "PMID 12595566: gel shifts suggest DEK enhances AP-2alpha DNA "
        "binding, and DEK stimulated transactivation of this promoter. "
        "Keep the twice-faster encounter and 2 T residence assumed in "
        "l04_dek_tfap2a. The ratio is assumed, the direction measured."
    )


class ApoeOutput(TgfaOutput):
    source = (
        "PMID 12595566, direction only. The l04_mnt completion share "
        "per occupied element, equal for the bare and the DEK-bound "
        "dimer, with rapid processing and export. DEK acts on occupancy "
        "alone here; no separate weight is claimed for its state."
    )


class ApoeSecretion(AdiponectinSecretion):
    source = (
        "Keep the 0.5/T secretory step of the adiponectin route, a 2 T "
        "interval from completed chain to secreted protein. It absorbs "
        "signal peptide cleavage, transit, glycosylation and exocytosis, "
        "counting one chain as one secreted unit and not as a "
        "lipoprotein particle. No measured APOE secretion rate found."
    )


vacant, bare, with_dek = (cell.stock(nucleus, key, U) for key in (
    "apoe_ap2_vacant", "apoe_tfap2a_dimer", "apoe_tfap2a_dimer_dek",
))
message, inactive, engaged, precursor, outside = (cell.stock(cytosol, key, U) for key in (
    "apoe_mrna", "apoe_inactive_mrna", "apoe_ribosomes", "new_apoe", "apoe_outside",
))
# The vacant element is drawn by both occupancy routes, so its one
# policy sits here. Each occupied state is drawn only by its own
# release, the message only by its decay, the completed chain only by
# secretion. The AP-2alpha dimer keeps its policy in l07_tfap2a, and
# free DEK and the DEK-dimer pair theirs in l04_dek_tfap2a.
parts: tuple[Component, ...] = (
    ApoeAp2Site(free=ap2.dimer, vacant=vacant, bound=bare, opened=ac.opened,
                closed=ac.closed).named("l07_apoe_ap2_binding"),
    ApoeDekSite(free=dek.pair, vacant=vacant, bound=with_dek, opened=ac.opened, closed=ac.closed,
                association=2 / (U * T)).named("l07_apoe_dek_ap2_binding"),
    *(ApoeOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                 available=state, message=message).named(f"l07_apoe_{label}_output")
      for state, label in ((bare, "ap2"), (with_dek, "dek_ap2"))),
    Access(pool=vacant).named("l07_apoe_ap2_vacant_access"),
    tr.MessageDecay(message=message, inactive=inactive).named("l07_apoe_message_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged,
                   product=precursor).named("l07_translate_apoe"),
    ApoeSecretion(precursor=precursor, secreted=outside).named("l07_apoe_secretion"),
    degradation(outside, 0.05 / T,
                source="Assume 20 T effective clearance of extracellular APOE, lumping diffusion "
                       "from the pericellular space. No single-cell rate found."),
)
# 0.001 U of the 1 U background locus weight, as at the other single
# promoters. Element vacant, nothing made yet.
start: dict[Stock, Quantity] = {
    vacant: 0.001 * U,
    **{s: 0 * U for s in (bare, with_dek, message, inactive, engaged, precursor, outside)},
}
